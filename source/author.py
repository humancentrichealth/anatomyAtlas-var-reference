"""Wave 66 reference calibration, adapted from Wave 65 jejunal and Wave 59 enteric authoring.
Copyright (c) 2026 Timothy Charles Holborn
CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from math import atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path
from struct import unpack_from
from itertools import product
import io
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SYNTH = Path(r"C:\github\synth\target-prod\debug\synth.exe")
SYNTH_SHA = "8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
RIGHTS = "Copyright (c) 2026 Timothy Charles Holborn"
LICENSE = "CC BY-NC-ND 4.0"
LICENSE_IRI = "https://creativecommons.org/licenses/by-nc-nd/4.0/"
HEADER = f"# {RIGHTS}\n# {LICENSE} {LICENSE_IRI}\n"
ASSET_IRI = "urn:qualia:anatomy:medical-atlas:variant:adult-reference:human-adult-and-developmental-anthropometric-allometric-reference-variation-calibration-envelope-skl2:r1"
SLUG = ASSET_IRI.split(":")[-2]
JOB = "VAR-REFERENCE"
PRODUCER = "w66-p6-var-reference-calibration"
RUN = os.getenv("REFERENCE_RUN", "native-d")
ATTEMPT = HERE / RUN
CANONICAL = HERE / "canonical"
QUICK_LATTICE = RUN == "native-d" or os.getenv("REFERENCE_LOWER_DENSITY") == "1"
LOCAL_SECONDARY = RUN == "native-d"
SURFACE_ANGLE_COUNT = 64 if QUICK_LATTICE else 128
LIMB_CHORD_COUNT = 16 if QUICK_LATTICE else 24
NS = "https://schema.qualiadb.org/medical-atlas#"
WALL = ASSET_IRI + "#reference-axial-body-envelope"
CAVITIES = tuple(ASSET_IRI+"#"+name for name in (
    "reference-thoracoabdominal-calibration-lumen","reference-craniospinal-calibration-lumen"))
VAULT_FMA = Path(r"C:\github\ontology\biomedical\FMA\fma.q42")
VAULT_UBERON = Path(r"C:\github\ontology\biomedical\uberon\uberon.q42")


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def pin(path, expected=None):
    actual = sha(path)
    if expected and actual != expected:
        raise SystemExit(f"digest mismatch {path}\n expected {expected}\n actual   {actual}")
    return {"path": Path(path).as_posix(), "sha256": actual, "bytes": Path(path).stat().st_size}


def write_text(path, text, overwrite=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        prior = path.read_text(encoding="utf-8")
        if prior != text and not overwrite:
            raise SystemExit(f"refusing to overwrite differing {path}")
        if prior == text:
            return pin(path)
    path.write_text(text, encoding="utf-8", newline="\n")
    return pin(path)


def fmt(value):
    text = f"{value:.9f}".rstrip("0").rstrip(".")
    if text == "-0":
        return "0"
    return text


def native(cwd, args, log=None, timeout=3600, check=True):
    heartbeat()
    pin(SYNTH,SYNTH_SHA)
    env={**os.environ,"SYNTH_INPUT_ROOT":r"C:\github","SYNTH_OUTPUT_ROOT":str(HERE)}
    command=[str(SYNTH),*map(str,args)]
    if log is None:
        return subprocess.run(command,cwd=cwd,env=env,timeout=timeout,capture_output=True,encoding="utf8",check=check)
    log.parent.mkdir(parents=True,exist_ok=True)
    with log.open("wb") as stream:
        result=subprocess.run(command,cwd=cwd,env=env,timeout=timeout,stdout=stream,stderr=subprocess.STDOUT)
    if check and result.returncode:
        raise subprocess.CalledProcessError(result.returncode,command,output=log.read_text(encoding="utf8",errors="replace"))
    return result


def vibe_sections(rings):
    return ",\n".join("[" + ",".join("["+",".join(f"{axis:.9f}" for axis in point)+"]"
                       for point in ring) + "]" for ring in rings)

def loft(name, rings, caps=True, samples=2):
    return (f'let {name} = capability.invoke("hypermedia.manifold.loft", {{'
            f'sections: [{vibe_sections(rings)}], interpolation: "cubic",'
            f' samples: {samples}, caps: {str(caps).lower()} }});')


def assembly(name, parts):
    rows = ",".join(f'{{key: "{part}", mesh: {part}}}' for part in parts)
    return (f'let {name} = capability.invoke("hypermedia.manifold.sweep_assembly_profile",'
            f' {{title: "{name}", parts: [{rows}] }});')


def file_bank(lines, entries):
    return "\n".join(lines) + "\nlet mut asset = {files: [\n" + ",\n".join(
        f'{{key: "{key}", resource: {handle}}}' for key,handle in entries.items()
    ) + "\n]};\n"


def section_bytes(path, wanted):
    data = Path(path).read_bytes()
    if data[:6] != b"10d\0\2\0":
        raise ValueError(f"Unexpected 10D header in {path}")
    table, count = unpack_from("<II",data,56)
    for i in range(count):
        row = table+24*i
        if data[row] == wanted:
            pos,size = unpack_from("<II",data,row+4)
            return data[pos:pos+size]
    raise ValueError(f"Missing 10D section {wanted:#x} in {path}")


def mesh_data(path):
    mesh = section_bytes(path, 1)
    flags, verts, tris = unpack_from("<H2xII",mesh,0)
    quantized = [unpack_from("<3H",mesh,40+6*i) for i in range(verts)]
    face_format, width = ("<3H",6) if flags & 1 else ("<3I",12)
    faces = [unpack_from(face_format,mesh,40+6*verts+width*j) for j in range(tris)]
    lo,hi = unpack_from("<3f",mesh,12),unpack_from("<3f",mesh,24)
    xyz = [tuple(a+(b-a)*v/65535 for a,b,v in zip(lo,hi,q)) for q in quantized]
    return quantized,xyz,faces,[lo,hi]


def topology(path):
    quantized,points,faces,bounds = mesh_data(path)
    lookup = dict(zip(quantized,points))
    edges = Counter()
    winding = Counter()
    neighbors = defaultdict(set)
    degenerate = 0
    for i,j,k in faces:
        tri = [quantized[i],quantized[j],quantized[k]]
        if len(set(tri)) != 3:
            degenerate += 1
            continue
        for a,b in zip(tri,tri[1:]+tri[:1]):
            pair = tuple(sorted((a,b)))
            edges[pair] += 1
            winding[pair] += 1 if a < b else -1
            neighbors[a].add(b)
            neighbors[b].add(a)
    found = set()
    groups = []
    owners = {}
    for seed in sorted(neighbors):
        if seed in found:
            continue
        stack = [seed]
        found.add(seed)
        verts = []
        while stack:
            p = stack.pop()
            verts.append(lookup[p])
            owners[p] = len(groups)
            for n in neighbors[p]-found:
                stack.append(n)
                found.add(n)
        groups.append({"vertices":len(verts),"boundsM":[[f(v[i] for v in verts) for i in range(3)]
                         for f in (min,max)],"signedVolumeMm3":0.0,"boundaryEdges":0,
                       "nonmanifoldEdges":0,"inconsistentWindingEdges":0})
    for (a,b), uses in edges.items():
        g = groups[owners[a]]
        g["boundaryEdges"] += uses==1
        g["nonmanifoldEdges"] += uses>2
        g["inconsistentWindingEdges"] += winding[(a,b)]!=0
    for i,j,k in faces:
        a,b,c = points[i],points[j],points[k]
        if quantized[i] not in owners:
            continue
        cross = (b[1]*c[2]-b[2]*c[1],b[2]*c[0]-b[0]*c[2],b[0]*c[1]-b[1]*c[0])
        groups[owners[quantized[i]]]["signedVolumeMm3"] += 1e9 * sum(x*y for x,y in zip(a,cross))/6
    defects = [dict(uses=uses,endpointsM=[lookup[a],lookup[b]])
               for (a,b),uses in edges.items() if uses!=2]
    return dict(triangles=len(faces),boundsM=bounds,degenerate=degenerate,components=groups,
                defectiveEdges=defects, passClosed=(not degenerate and not defects and not any(winding.values())))


def cut_contours(surface, plane):
    """Measure closed cavity contours in the native triangle surface."""
    pivot = max(range(3), key=lambda axis: abs(plane[axis]))
    axes = [axis for axis in range(3) if axis != pivot]
    graph = defaultdict(set)
    for triangle in surface:
        values = [sum(p[i]*plane[i] for i in range(3)) + plane[3] for p in triangle]
        hits = set()
        for i in range(3):
            j = (i + 1) % 3
            if (values[i] < 0) == (values[j] < 0):
                continue
            t = values[i] / (values[i] - values[j])
            hits.add(tuple(round((triangle[i][axis] + t*(triangle[j][axis] - triangle[i][axis])) * 1e8)
                           for axis in axes))
        if len(hits) == 2:
            first, second = hits
            graph[first].add(second)
            graph[second].add(first)
    remaining = set(graph)
    loops = []
    open_vertices = sum(len(neighbors) != 2 for neighbors in graph.values())
    while remaining:
        first = min(remaining)
        stack, component = [first], {first}
        while stack:
            point = stack.pop()
            unseen = graph[point] - component
            component.update(unseen)
            stack.extend(unseen)
        remaining.difference_update(component)
        if len(component) < 3 or any(len(graph[point]) != 2 for point in component):
            continue
        points, visited = [first], {first}
        previous, point = first, min(graph[first])
        while point not in visited:
            points.append(point)
            visited.add(point)
            following, = graph[point] - {previous}
            previous, point = point, following
        if point != first or visited != component:
            raise ValueError("Closed mesh section failed to trace a simple polygon")
        pairs = list(zip(points, points[1:] + points[:1]))
        moments = [(a[0]*b[1]-a[1]*b[0], a, b) for a, b in pairs]
        twice_area = sum(c for c, _, _ in moments)
        if abs(twice_area) < 1:
            continue
        xyz = [0.0, 0.0, 0.0]
        for k, axis in enumerate(axes):
            xyz[axis] = sum(c*(a[k]+b[k]) for c, a, b in moments) * 1e-8 / (3*twice_area)
        xyz[pivot] = -(plane[3] + sum(plane[axis]*xyz[axis] for axis in axes)) / plane[pivot]
        area = abs(twice_area) * 0.5 * 1e-10 / abs(plane[pivot])
        loops.append((points, {"centroidM": xyz, "areaMm2": area}))

    def contains(polygon, point):
        x, y = point
        inside = False
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            if (p[1] > y) != (q[1] > y):
                inside ^= x < p[0] + (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1])
        return inside

    cavities = [meta for polygon, meta in loops
                if sum(contains(outer, polygon[0]) for outer, other in loops
                       if other["areaMm2"] > meta["areaMm2"]) % 2]
    return {"openVertices": open_vertices, "wallAndCavityContourCount": len(loops), "cavities": cavities, "loops": [{**meta, "planePointsM": [[v*1e-8 for v in p] for p in polygon]} for polygon,meta in loops]}


def field_read(path):
    raw = path.read_bytes()
    version, encoding, count = unpack_from("<HBxI",raw,4)
    if raw[:4]!=b"SDFB" or version not in (2,3) or encoding!=1:
        raise ValueError(f"Unsupported SDFB layout {path}")
    origin = unpack_from("<3f",raw,12)
    spacing = unpack_from("<3f",raw,24)
    scale = unpack_from("<f",raw,36)[0]
    size = tuple(8*n for n in unpack_from("<3I",raw,40))
    stride = (len(raw)-64)//count
    assert 64 + count*stride == len(raw)
    distances = {}
    for i in range(count):
        start = 64+i*stride
        x,y,z,level = unpack_from("<IIIB",raw,start)
        if level != 0:
            raise ValueError("Expected an unrefined field")
        for j,val in enumerate(unpack_from("<512h",raw,start+64)):
            distances[(x*8+j%8,y*8+j//8%8,z*8+j//64)] = val*scale
    return origin,spacing,scale,size,distances


def heartbeat():
    ATTEMPT.mkdir(parents=True, exist_ok=True)
    (ATTEMPT / "heartbeat.txt").write_text(datetime.now(timezone.utc).isoformat(), encoding="utf-8")


def write_json(path, record, overwrite=False):
    return write_text(path, json.dumps({"copyright":RIGHTS,"license":LICENSE,"licenseIri":LICENSE_IRI,**record},indent=2)+"\n",overwrite=overwrite)


def compile_mesh(variable, mesh, identifier):
    return (f'let {variable} = capability.invoke("hypermedia.manifold.compile_10d",'
            f' {{mesh: {mesh}, entity_iri: "{ASSET_IRI}#{identifier}"}});')


def preflight(vibe):
    forbidden=r'seal_leaf_assembly_10d|compile_vertebrate_anatomy_10d|import_mesh|fovea_cutter|op\s*:\s*"union"|scale\s*:\s*\[\s*-1|anatomy-wave66-[^/"]*\.q42'
    if re.search(forbidden,vibe):
        raise ValueError("Vibe violates approved native operations or vault locality")


def run_source(folder,vibe):
    source=folder/"source.vibe"
    write_text(source,vibe)
    preflight(source.read_text(encoding="utf-8"))
    output=folder/"export"
    hmc=folder/"source-leaf.hmc"
    if not hmc.is_file():
        native(folder,["produce","--profile","files","--quality-profile","production16",
                       "--source",source,"--out",hmc,"--export-dir",output],folder/"produce.log")
    return output


def subtract(a,b):
    return tuple(v-w for v,w in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def dot(a,b):
    return sum(v*w for v,w in zip(a,b))


def intersects_segment_triangle(a,b,u,v,w):
    edge = subtract(b,a)
    side1,side2 = subtract(v,u),subtract(w,u)
    x = cross(edge,side2)
    det = dot(side1,x)
    if abs(det)<1e-15:
        return False
    q = subtract(a,u)
    s = dot(q,x)/det
    if not 1e-8<s<1-1e-8:
        return False
    r = cross(q,side1)
    t = dot(edge,r)/det
    if t<=1e-8 or s+t>=1-1e-8:
        return False
    return 1e-8<dot(side2,r)/det<1-1e-8


def proper_intersections(path, additional=None):
    """Screen strict nonadjacent edge/face crossings on quantized native geometry."""
    raw,vertices,faces,_ = mesh_data(path)
    if additional is not None:
        _,extra_vertices,extra_faces,_ = mesh_data(additional)
        shift=len(vertices)
        extra_indices=[tuple(i+shift for i in face) for face in extra_faces]
        raw=vertices+extra_vertices
        vertices.extend(extra_vertices)
        faces.extend(extra_indices)
    triangles = [tuple(vertices[index] for index in face) for face in faces]
    bounds = [(tuple(min(v[i] for v in t) for i in range(3)),tuple(max(v[i] for v in t) for i in range(3)))
              for t in triangles]
    bins = defaultdict(list)
    found = []
    for i,(lo,hi) in enumerate(bounds):
        cells = list(product(*(range(int(a//.025),int(b//.025)+1) for a,b in zip(lo,hi))))
        earlier = set(j for cell in cells for j in bins[cell])
        for cell in cells:
            bins[cell].append(i)
        current = triangles[i]
        for j in earlier:
            other_lo,other_hi = bounds[j]
            if any(a>d or b<c for a,b,c,d in zip(lo,hi,other_lo,other_hi)):
                continue
            if {raw[k] for k in faces[i]} & {raw[k] for k in faces[j]}:
                continue
            other = triangles[j]
            if any(intersects_segment_triangle(a,b,*target)
                   for source,target in ((current,other),(other,current))
                   for a,b in zip(source,source[1:]+source[:1])):
                found.append((i,j))
                if len(found)>=25:
                    return {"properCrossings":found,"stoppedAt25":True}
    return {"properCrossings":found,"stoppedAt25":False}


def read_cbor(stream):
    # QBDL v1 writes a definite-length CBOR footer.
    def take(count):
        data = stream.read(count)
        if len(data) != count:
            raise ValueError("Truncated CBOR footer")
        return data

    header = take(1)[0]
    kind, extra = divmod(header, 32)
    if extra >= 28:
        raise ValueError("Unsupported CBOR header")
    value = extra if extra < 24 else int.from_bytes(take(1 << (extra - 24)), "big")
    if kind == 0:
        return value
    if kind == 1:
        return -1 - value
    if kind == 2:
        return take(value)
    if kind == 3:
        return take(value).decode("utf-8")
    if kind == 4:
        return [read_cbor(stream) for _ in range(value)]
    if kind == 5:
        return {read_cbor(stream): read_cbor(stream) for _ in range(value)}
    if kind == 7 and extra in (20, 21, 22):
        return {20: False, 21: True, 22: None}[extra]
    raise ValueError("Unsupported CBOR type in package index")


def verify_hmc_members(bundle, export, names):
    """Verify native bundle contents against their indexed and exported bytes."""
    verified = {}
    with bundle.open("rb") as stream:
        header = stream.read(64)
        version, flags, count, start, size, total = unpack_from("<HHIQQQ", header, 4)
        if header[:4] != b"QBDL" or version != 1 or total != bundle.stat().st_size or start+size != total:
            raise RuntimeError(f"Invalid QBDL bundle structure: {bundle}")
        stream.seek(start)
        index = io.BytesIO(stream.read(size))
        rows = read_cbor(index)
        entries = {row["key"]:row for row in rows}
        if count != len(entries) or index.tell() != size:
            raise RuntimeError(f"Invalid QBDL member index: {bundle}")
        for name in names:
            key = "outputs/" + name
            row = entries[key]
            offset,length = row["offset"],row["length"]
            if offset < 64 or offset%(4096 if flags & 1 else 64) or offset+length > start:
                raise RuntimeError(f"Invalid QBDL member extent: {key}")
            stream.seek(offset)
            data = stream.read(length)
            digest = sha256(data).hexdigest()
            if digest != bytes(row["sha256"]).hex() or digest != sha(export/name):
                raise RuntimeError(f"QBDL member digest mismatch: {key}")
            verified[key] = digest
    return verified


def identity_from_10d(path):
    raw = path.read_bytes()
    table,count = unpack_from("<II",raw,56)
    sections = {raw[table+24*i]:section_bytes(path,raw[table+24*i]) for i in range(count)}
    mid = sections[15]
    fields = {}
    for row in range(112,len(mid),48):
        kind = unpack_from("<H",mid,row+8)[0]
        section = unpack_from("<I",mid,row+20)[0]
        pos,size = unpack_from("<QQ",mid,row+28)
        fields[kind] = sections.get(section,b"")[pos:pos+size]
    _,nv,nt = unpack_from("<H2xII",sections[1])
    return {"has_holo":fields.get(0x306,b"")[:4]==b"HOLO",
            "has_sdfb":fields.get(0x307,b"")[:4]==b"SDFB" or sections.get(24,b"")[:4]==b"SDFB",
            "has_cbld":fields.get(0x305,b"")[:4]==b"CBLD",
            "has_aref":0x301 in fields,"has_skl2":sections.get(16,b"")[:4]==b"SKL2",
            "mesh_triangle_count":nt,"mesh_vertex_count":nv,
            "fieldKinds":[f"{k:#05x}" for k in sorted(fields)],
            "sectionKinds":[f"{k:#04x}" for k in sorted(sections)]}


def sparql(vault, query):
    result=native(ATTEMPT,["sparql","--vault",vault,"--query",query,"--format","json","--limit",1000])
    return json.loads(result.stdout)["bindings"]


def confirm_identity():
    tests=[]
    for vault,iri,label,part in ONTOLOGY:
        query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}"
        values=[row["?label"].removesuffix("@en") for row in sparql(vault,query)]
        assert label in values,(iri,values)
        tests.append({"vault":pin(vault),"iri":iri,"expected":label,"part":part,"query":query,"labels":values})
    return tests


def prefixes():
    return HEADER+f'''@prefix a: <{NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix xsd: <http://www.w3.org/2001/XMLSchema#> .
'''


def quote(value):
    return json.dumps(value,ensure_ascii=False)


def manifest():
    rows=[HEADER.rstrip(),"schema: yaml-ld-q42/v2",f"asset_id: {ASSET_IRI}",
          f"copyright: {quote(RIGHTS)}",f"license: {quote(LICENSE)}",f"license_iri: {LICENSE_IRI}",
          "species: Homo sapiens","age: adult-reference","donor: undetermined",
          'coordinate_frame: "+X atlas left, +Y mucosal-apical, +Z anterior"',
          "geometry_unit: m","scale_ratio: 1",f"section_adjudication: {quote(ADJUDICATION)}","native_sections:"]
    for name,(plane,index,label,_,reason) in PLANES.items():
        rows.extend([f"  - roster_key: {'midsagittal-percentile-envelope' if name.startswith('para') else name}",f"    display_label: {quote(label)}",
                     f"    plane_abcd: {json.dumps(plane)}",f"    signed_coordinate_offset_m: {-plane[3]:.7f}",
                     "    angle_from_prescribed_degrees: 0",f"    lumen_iri: {quote(CAVITIES[index])}",
                     f"    wall_iri: {quote(WALL)}",f"    reason: {quote(reason)}"])
    rows.extend(["strata:",'  L0: "Unrefined signed regional calibration fields, resolutions 56 and 48"',
                 '  L1: "SKL2 segmented anthropometric reference stations"',
                 '  L2: "Continuous radial depth through posed trunk envelope"',
                 '  L3: "Visceral chemical kinetics unbound"',
                 '  L4: "Adult and developmental anthropometric fixtures"',
                 '  L5: "Broad survey cohort labels, no environmental model"',"  L6: L6QuantumPhysics",
                 'quantum_physics: "Unbound parameters"',f"scope: {quote(MODEL_SCOPE)}"])
    return "\n".join(rows)+"\n"


def prepare_overlay(ontology):
    folder=CANONICAL
    assets={
        "source.vibe":(ATTEMPT/"geometry/source.vibe").read_text(encoding="utf8"),
        "element.n3":element_graph(),"manifest.q42.yaml":manifest(),
        "partonomy-rules.n3":prefixes()+"{ ?part a:partOf ?whole . ?whole a:partOf ?root . } => { ?part a:partOf ?root . } .\n",
        "authorship.n3":prefixes()+f'<{ASSET_IRI}> dct:creator "Timothy Charles Holborn" ; dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> .\n',
        "element.shex":HEADER+f'PREFIX a: <{NS}>\nPREFIX xsd: <http://www.w3.org/2001/XMLSchema#>\nSTART = @<NativeSection>\n'
        '<NativeSection> { a:sectionKey xsd:string ; a:sectionWall IRI ; a:sectionLumen IRI ; a:plane xsd:string }\n',
        "species.md":HEADER+"\n## Homo sapiens, adult reference\n\n"+MODEL_SCOPE+"\n\n"+
        "\n".join(f"- {value} [{key}]({key})" for key,value in REFERENCES.items())+"\n",
        "element.shacl.ttl":prefixes()+'''
a:NativeSectionShape a sh:NodeShape ; sh:targetClass a:NativeSection ;
    sh:property a:SectionKeyProperty, a:SectionWallProperty, a:SectionLumenProperty, a:SectionPlaneProperty .
a:SectionKeyProperty a sh:PropertyShape ; sh:path a:sectionKey ; sh:minCount 1 ; sh:maxCount 1 ; sh:datatype xsd:string .
a:SectionWallProperty a sh:PropertyShape ; sh:path a:sectionWall ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:SectionLumenProperty a sh:PropertyShape ; sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:SectionPlaneProperty a sh:PropertyShape ; sh:path a:plane ; sh:minCount 1 ; sh:maxCount 1 ; sh:datatype xsd:string .
''',
    }
    assets["rights/authorship.n3"]=assets["authorship.n3"]
    for name,doc in assets.items():
        write_text(folder/name,doc)
    write_json(folder/"source-register.json",{"synth":pin(SYNTH,SYNTH_SHA),"ontologyReadback":ontology,"literature":REFERENCES})
    query=f"SELECT ?n ?c ?p WHERE {{ ?s <{NS}sectionKey> ?n . ?s <{NS}sectionLumen> ?c . ?s <{NS}plane> ?p . }}"
    results=[]
    triple_sets=[]
    for key in ("element",SLUG):
        vault=folder/f"{key}.q42"
        if not vault.is_file():
            native(folder,["compile","--source",folder/"element.n3","--out",vault,"--format","n3"],folder/f"{key}-compile.log")
        sections=sparql(vault,query)
        got=sorted((row["?n"],row["?c"].strip("<>"),json.loads(row["?p"])) for row in sections)
        expected=sorted((name,CAVITIES[index],plane) for name,(plane,index,*_) in PLANES.items())
        assert got==expected,(got,expected)
        triples=sparql(vault,"SELECT ?s ?p ?o WHERE { ?s ?p ?o }")
        triple_sets.append(sorted(json.dumps(row,sort_keys=True) for row in triples))
        results.append(dict(vault=pin(vault),sections=sections,tripleCount=len(triples)))
    assert triple_sets[0]==triple_sets[1]
    write_json(folder/"semantic-parity.json",{"parity":True,"byteEqual":results[0]["vault"]["sha256"]==results[1]["vault"]["sha256"],
                                          "namedSectionQuery":query,"graphs":results})
    return list(assets)


def native_cut_receipt(run):
    result={}
    for name,(plane,index,label,_,reason) in PLANES.items():
        path=run/"export/sections"/(name+".json")
        source=run/"export"/(CAVITIES[index].split("#")[1]+".10d")
        data=json.loads(path.read_text(encoding="utf8"))
        actual=[(g["surface_region"],g["iri"]) for g in data["pick_groups"]]
        assert [(0,WALL),(1,WALL),(2,CAVITIES[index])]==actual
        assert data["source_sha256"]==sha(source) and data["plane_abcd"]==plane
        assert data["cut_wall_triangles"]>=200 and data["lumen_triangles"]>=350
        result[name]={**data,"geometryGate":True,"sourceShaBound":True,"source":pin(source),"descriptor":pin(path),
                      "displayLabel":label,"rosterPlane":"midsagittal-percentile-envelope" if name.startswith("para") else name,"angleDegrees":0,"offsetM":-plane[3],"reason":reason}
    return result


def cavity_iri_gate(run,leaf):
    wire=section_bytes(leaf,8)
    rig=section_bytes(leaf,16)
    assert wire.startswith(b"CBLD") and rig.startswith(b"SKL2")
    version,_,count=unpack_from("<HHH",rig,4)
    assert version==2
    joints={h:(i,parent) for i in range(count) for h,parent in [unpack_from("<QH",rig,32+i*64)]}
    hits={iri:iri.encode("utf8") in wire for iri in CAVITIES}
    children={}
    for iri in CAVITIES:
        h=0xcbf29ce484222325
        for byte in iri.encode("utf8"):
            h=((h^byte)*0x100000001b3)&0xffffffffffffffff
        h&=0x0fffffffffffffff
        index,parent=joints[h]
        assert index>0 and parent==0,(index,parent)
        children[iri]={"index":index,"parent":parent,"identityHex":f"{h:016x}"}
    assert all(hits.values())
    cuts=native_cut_receipt(run)
    result={"pass":True,"geometryPass":True,"numericRosterPass":True,"approvedScopePass":True,
            "primaryFullCavityIris":hits,"skl2Children":children,"jointCount":count,"sections":cuts}
    write_json(run/"cavity-iri-gate.json",result)
    return result


def reopen_overlay(run,hmc):
    folder=run/"strict"
    folder.mkdir(exist_ok=True)
    strict=folder/f"{SLUG}.hmc"
    if not strict.is_file():
        native(run,["produce","--reopen",hmc,"--out",strict,"--export-dir",folder/"export",
                    "--present",folder/f"{SLUG}.html"],run/"strict-reopen.log")
    assert sha(hmc)==sha(strict)
    return strict


def preview_overlay(run,hmc,leaf):
    preview=run/"preview"
    if not preview.exists():
        native(run,["preview","--asset",leaf,"--out",preview,"--hmc",hmc,
                    "--asset-key",f"outputs/{SLUG}.10d"],run/"preview.log")
    return preview


def verify_overlay(run):
    result=native(run,["verify-outputs",run/"export"],run/"verify-outputs.log")
    return result


def validate_overlay(run,leaf,metrology):
    bounds = metrology["nativeMesh"]["boundsM"]
    extent = [b-a for a,b in zip(*bounds)]
    leaf_ref = {"source_id":ASSET_IRI,"kind":"q42_assertion"}
    rig = section_bytes(leaf,16)
    version,_,count = unpack_from("<HHH",rig,4)
    assert version==2
    rows = [32+i*64 for i in range(count)]
    assert {rig[row+48] for row in rows}=={0}
    strata = dict(re.findall(r"^  (L[0-6]): (.+)$",(run/"manifest.q42.yaml").read_text(encoding="utf-8"),re.M))
    fields = [
        {"name":"height_or_length_m","value":metrology["nativeMesh"]["boundsM"][1][1],"qudt_unit":"http://qudt.org/vocab/unit/M",
         "claim_basis":"ModelAssumption","references":[leaf_ref]},
        {"name":"body_mass_kg","value":{"status":"unknown","reason":"No patient mass. Survey fixture uses separate marginal quantile."},
         "qudt_unit":"http://qudt.org/vocab/unit/KiloGM","claim_basis":"Unknown"},
        {"name":"cortical_bmd_g_cm3","value":{"status":"unknown","reason":"No donor or measured cortical density."},
         "qudt_unit":"http://qudt.org/vocab/unit/GM-PER-CentiM3","claim_basis":"Unknown"},
        {"name":"kinematic_solver_regime","value":{"encoded":0,"name":"ArticulatedRigidBodyDca","joints":count},
         "claim_basis":"Derived","references":[leaf_ref]},
        {"name":"joint_swing_twist_limits","value":{"modeledLimitsRad":[list(unpack_from("<4f",rig,row+16))
                           for row in rows],"observedRangeOfMotion":"unknown"},
         "qudt_unit":"http://qudt.org/vocab/unit/RAD","claim_basis":"ModelAssumption","references":[leaf_ref]},
        {"name":"musculotendon_actuation_pathways","value":{"status":"unknown","reason":"Calibration stations carry reference lengths. No physiological actuation was inferred.",
              "encodedActuationPathways":unpack_from("<H",rig,14)[0]},
         "claim_basis":"Unknown","references":[leaf_ref]},
        {"name":"multiscale_strata_l0_l6","value":strata,"claim_basis":"Derived","references":[leaf_ref]},
    ]
    bindings = {p.name:pin(p) for p in (leaf,run/"element.n3",run/"element.shacl.ttl",run/"manifest.q42.yaml",
                                       run/"topology-and-openings.json")}
    ledger = {"subjectClass":"HumanAnatomy","bindings":bindings,"fields":fields,
              "nativeModeledExtentM":extent,"unknown":"Donor age, sex, mass, physiology and true anatomical dimensions."}
    write_json(run/"model-parameter-ledger.json",ledger)
    formatted=run/"element.n3"
    args = {"subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
            "data_ttl":formatted.read_text(encoding="utf8"),
            "shapes_ttl":(run/"element.shacl.ttl").read_text(encoding="utf-8")}
    messages = [
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26",
         "capabilities":{},"clientInfo":{"name":"w66-reference-author","version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":args}},
    ]
    env = {**os.environ,"SYNTH_INPUT_ROOT":r"C:\github","SYNTH_OUTPUT_ROOT":str(HERE)}
    result = subprocess.run([str(SYNTH),"mcp"],cwd=HERE,env=env,check=True,timeout=180,
                input="\n".join(map(json.dumps,messages))+"\n",encoding="utf-8",capture_output=True)
    (run/"validate-model.log").write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
    response = next(doc["result"] for doc in map(json.loads,filter(lambda l:l.startswith("{"),
                    result.stdout.splitlines())) if doc.get("id")==2)
    assert not response.get("isError"),response
    content = response.get("structuredContent") or json.loads(response["content"][0]["text"])
    write_json(run/"native-model-validation-receipt.json",dict(bindings=bindings,nativeMcpValidation=content,validationProjection="Canonical element.n3 and named SHACL properties."),overwrite=True)
    assert content["status"]=="pass" and content["populated_required"]==7,content
    assert content["shacl_extension_validation"]["conforms"],content["shacl_extension_validation"]
    assert content["container_10d_inspection"]["crc32c_valid"],content["container_10d_inspection"]
    return content

CDC = "https://www.cdc.gov/nchs/data/series/sr_03/sr03-050.pdf"
URATA = "https://doi.org/10.1002/hep.1840210515"
VAUTHEY = "https://pubmed.ncbi.nlm.nih.gov/11910568/"
MOSTELLER = "https://pubmed.ncbi.nlm.nih.gov/3657876/"
REFERENCES = {
    CDC:"NHANES August 2021–August 2023, female rows, Tables 1 and 3 mass, Tables 5 and 7 stature, Tables 11 and 12 waist.",
    URATA:"CT-derived standard liver volume equation based on body surface area measured in Japanese pediatric and adult clinical cohorts.",
    VAUTHEY:"Comparison source for the between-cohort uncertainty in morphometric liver predictions.",
    MOSTELLER:"Body surface area calculation from height centimetres and mass kilograms.",
}
# Age-band rows in P05, P50 and P95 order. Stature and waist are metres, mass is kilograms.
COHORTS = {
    "girls-06-07":((1.131,1.222,1.343),(.495,.573,.784),(18.0,24.5,40.2),(6,7),(.182,.475)),
    "girls-12-13":((1.422,1.572,1.666),(.625,.749,.973),(36.6,52.3,81.4),(12,13),(.155,.486)),
    "women-20-29":((1.532,1.633,1.746),(.685,.853,1.273),(47.6,68.9,121.3),(20,29),(.140,.496)),
}
PERCENTILES=(5,50,95)
PRIMARY="women-20-29"
MODEL_SCOPE = (
    "Weighted U.S. female NHANES marginal stature, waist and mass percentiles define nine independent reference fixtures. "
    "Pairing equal marginal ranks yields synthetic silhouettes; the joint population distribution and patient geometry are unknown. "
    "The head-to-foot axial envelope omits arms and uses authored proportions for cranial, neck, chest, pelvic and leg landmarks. "
    "Local cavity boundaries are regional calibration fixtures, with cervical and upper thoracic spinal extent. "
    "Native liver cast volumes are fitted to the Urata standard-liver-volume prediction, an allometric illustration of a Japanese clinical regression applied to synthetic U.S. inputs. "
    "These volumes have no independent population percentile claim. "
    "Continuous radial coordinates are defined from inner calibration interface to external surface in the trunk, separate from histological tissue depths."
)
ADJUDICATION="Rule 9a: the exact midsagittal mesh plane includes both calibration cavities. The parallel parasagittal thoracoabdominal pick plane isolates only its prescribed target. Coronal and axial orientations are preserved. Rule 9b: the secondary 48-cell coronal field is sampled from a same-frame head/neck-only shell. It preserves the complete craniospinal fixture and removes lower-body extent below Y=1.289 m."
PLANES={
    "parasagittal-thoracoabdominal-envelope":([1,0,0,-.081],0,"Parasagittal thoracoabdominal percentile envelope",True,
        "Original midsagittal plane intersects both cavities. A parallel +81 mm left offset passes within the thoracoabdominal fixture beyond the cranium calibration width."),
    "coronal-allometric-variation":([0,0,1,.057],1,"Coronal craniospinal allometric variation",True,
        "Posterior coronal station Z=-57 mm intersects the continuous craniospinal fixture and clears the anterior thoracoabdominal fixture."),
    "axial-trunk-reference":([0,1,0,-.67*1.633],0,"Axial trunk reference",True,
        "Y=67% of adult median stature, below the modeled craniospinal calibration fixture."),
}
ONTOLOGY=(
    (VAULT_FMA,"http://purl.org/sig/ont/fma/fma7197","Liver","allometric-liver-reference"),
    (VAULT_UBERON,"http://purl.obolibrary.org/obo/UBERON_0002107","liver","allometric-liver-reference"),
)


def measurements(cohort,percentile):
    stature,waist,mass,ages,proportions=COHORTS[cohort]
    if not 5 <= percentile <= 95:
        raise ValueError("Percentile must be in [5, 95]")
    i=0 if percentile<=50 else 1
    fraction=(percentile-PERCENTILES[i])/45
    def interpolate(values):
        return values[i]+fraction*(values[i+1]-values[i])
    height=interpolate(stature)
    body_mass=interpolate(mass)
    bsa=sqrt(100*height*body_mass/3600)
    return dict(statureM=height,waistM=interpolate(waist),massKg=body_mass,ages=ages,headFraction=proportions[0],
                crotchFraction=proportions[1],bsaM2=bsa,staturePercentile=percentile,
                liverMl=706.2*bsa+2.4)


def perimeter(points):
    return sum(hypot(a[0]-b[0],a[2]-b[2]) for a,b in zip(points,points[1:]+points[:1]))


def body_parts(cohort,percentile):
    m=measurements(cohort,percentile)
    h,w=m["statureM"],m["waistM"]
    crotch=m["crotchFraction"]*h
    head=m["headFraction"]*h
    head_base=h-head
    child=cohort=="girls-06-07"
    slender=(w/measurements(cohort,50)["waistM"]-1)
    waist_ring=[(cos(2*pi*i/SURFACE_ANGLE_COUNT),0,.69*sin(2*pi*i/SURFACE_ANGLE_COUNT)) for i in range(SURFACE_ANGLE_COUNT)]
    waist_rx=w/perimeter(waist_ring)
    waist_z=.69*waist_rx
    hip_x=h*(.093 if child else .095)*(1+.33*slender)
    hip_z=h*(.064 if child else .067)*(1+.42*slender)
    shoulder=h*(.103 if child else .114)*(1+.14*slender)
    neck=.032*h
    head_rx=head*(.365 if child else .350)
    head_z=head*(.429 if child else .425)
    trunk_stations=[
        (crotch,hip_x*.89,hip_z*.92,-.011*h,0),
        (crotch+.028*h,hip_x*.99,hip_z*1.00,-.012*h,.04),
        (.568*h,hip_x*1.05,hip_z*1.04,-.008*h,.035),
        (.605*h,(hip_x+waist_rx)*.50,(hip_z+waist_z)*.52,.001*h,.022),
        (.635*h,waist_rx,waist_z,.009*h,0),
        (.675*h,.42*shoulder+.58*waist_rx,.46*hip_z+.54*waist_z,.012*h,.041),
        (.715*h,.77*shoulder+.23*waist_rx,.54*hip_z+.46*waist_z,.010*h,.049),
        (.750*h,.93*shoulder,.53*hip_z+.47*waist_z,.007*h,.046),
        (.775*h,shoulder,.65*hip_z+.33*waist_z,0,.052),
        (.792*h,.77*shoulder,.76*hip_z,-.010*h,.038),
        (.81*h if head_base>.836*h else head_base-.025*h,.44*shoulder,.81*neck,-.016*h,.015),
        (head_base-.009*h,neck,neck*.91,-.012*h,.010),
        (head_base,head_rx*.63,head_z*.68,-.006*h,.025),
        (head_base+.14*head,head_rx*.78,head_z*.87,.000*h,.044),
        (head_base+.28*head,head_rx*.91,head_z*.99,.001*h,.052),
        (head_base+.43*head,head_rx,head_z,.000*h,.020),
        (head_base+.58*head,head_rx*.99,head_z*.98,-.004*h,.006),
        (head_base+.74*head,head_rx*.92,head_z*.90,-.008*h,.004),
        (head_base+.86*head,head_rx*.73,head_z*.73,-.011*h,0),
        (head_base+.94*head,head_rx*.52,head_z*.51,-.012*h,0),
        (head_base+.985*head,head_rx*.25,head_z*.26,-.013*h,0),
    ]
    rows=[]
    for y,rx,rz,z0,muscle in trunk_stations:
        ring=[]
        for i in range(SURFACE_ANGLE_COUNT):
            t=-pi/2+2*pi*i/SURFACE_ANGLE_COUNT
            relief=1+muscle*cos(4*t)
            z=rz*sin(t)*relief+z0
            # Small median facial projection avoids a sphere without authoring individual features.
            if head_base+.13*head < y < head_base+.44*head:
                z+=head*.070*max(0,sin(t))**15
            ring.append([0 if i in (0,SURFACE_ANGLE_COUNT//2) else rx*cos(t)*relief,y,z])
        rows.append(ring)
    trunk=rows
    pieces={}
    pieces["trunk"]=trunk
    pieces["vertex"]=[trunk[-1],[[0,h,-.013*h] for _ in trunk[-1]]]
    for side in (1,-1):
        half=trunk[0][:SURFACE_ANGLE_COUNT//2+1] if side==1 else trunk[0][SURFACE_ANGLE_COUNT//2:]+trunk[0][:1]
        seam_a,seam_b=half[-1],half[0]
        half=half+[[0,crotch,seam_a[2]+(seam_b[2]-seam_a[2])*j/LIMB_CHORD_COUNT] for j in range(1,LIMB_CHORD_COUNT)]
        cx=side*hip_x*.49
        angles=[atan2(z+.011*h,x-cx) for x,_,z in half]
        tracks=[
            (0,.043*h,.032*h,.052*h,.052*h),
            (.012*h,.043*h,.034*h,.058*h,.052*h),
            (.035*h,.038*h,.026*h,.050*h,.035*h),
            (.066*h,.040*h,.015*h,.031*h,.001*h),
            (.130*h,.043*h,.019*h,.026*h,-.005*h),
            (.205*h,.047*h,.028*h,.034*h,-.007*h),
            (.254*h,.049*h,.026*h,.032*h,-.003*h),
            (.295*h,.050*h,.028*h,.032*h,.003*h),
            (.351*h,.050*h,.040*h*(1+.24*slender),.046*h*(1+.32*slender),.001*h),
            (.414*h,.052*h,.044*h*(1+.20*slender),.053*h*(1+.30*slender),-.004*h),
            (crotch-.023*h,abs(cx),hip_x*.42,hip_z*.83,-.009*h),
        ]
        key="left" if side==1 else "right"
        leg=[[[side*x+rx*cos(t),y,z+rz*sin(t)] for t in angles] for y,x,rx,rz,z in tracks]
        pieces[key+"_leg"]=leg
        pieces[key+"_inguinal_transition"]=[leg[-1],half]
        pieces[key+"_sole"]=[[[side*.043*h,0,.052*h] for _ in angles],leg[0]]
    return pieces


def polar(stations,count=64,negative=False,wave=.03):
    result=[]
    for y,x,z,rx,rz in stations:
        points=[[x+rx*cos(t)*(1+wave*cos(3*t)),y,z+rz*sin(t)*(1+wave*cos(3*t))]
                for t in (2*pi*i/count for i in range(count))]
        result.append(points[::-1] if negative else points)
    return result


def calibration_profiles(cohort,percentile):
    m=measurements(cohort,percentile)
    h=m["statureM"]
    head=h*m["headFraction"]
    w=m["waistM"]/measurements(cohort,50)["waistM"]
    trunk_scale=(h/1.633)*w**.36
    tr=polar([(fy*h,0,z*trunk_scale,rx*trunk_scale,rz*trunk_scale) for fy,z,rx,rz in (
        (.560,.027,.026,.028),(.572,.027,.056,.044),(.599,.024,.092,.055),
        (.635,.024,.100,.058),(.670,.026,.105,.068),(.705,.027,.115,.069),
        (.728,.029,.127,.067),(.743,.027,.111,.061),(.755,.025,.086,.050),
        (.764,.022,.052,.033),(.768,.022,.022,.018)
    )],negative=True)
    cranial=predict_cranial(head,h)
    return tr,cranial


def predict_cranial(head,h):
    neck_base=h-head
    scale=head/(1.633*.14)
    profiles=[
        (max(.813*h,neck_base-.060*h),-.030,.004,.006),
        (neck_base-.037*h,-.031,.010,.010),(neck_base-.019*h,-.031,.013,.014),
        (neck_base-.006*h,-.030,.014,.014),
        (neck_base+.10*head,-.029,.019,.020),(neck_base+.22*head,-.026,.034,.037),
        (neck_base+.36*head,-.022,.049,.056),(neck_base+.49*head,-.019,.053,.060),
        (neck_base+.59*head,-.018,.049,.054),(neck_base+.67*head,-.017,.038,.045),
        (neck_base+.72*head,-.018,.023,.027),(neck_base+.76*head,-.019,.007,.009),
    ]
    # Younger age bands have a larger crown-to-stature ratio and shorter neck.
    return polar([(y,0,z*scale,rx*scale,rz*scale) for y,z,rx,rz in sorted(profiles)],negative=True,wave=.015)

def loft_patch(key,rings,linear=False,samples=3):
    rows=[loft(key+"_raw" if linear else key,rings,caps=False,samples=samples)]
    if linear:
        # Two profile rings always produce linear samples; the native weld
        # discards zero-area fan triangles before assembly.
        rows.append(f'let {key} = capability.invoke("hypermedia.manifold.realize_instances", {{instances: {{prototype: {key}_raw, points: [[0,0,0]]}}}});')
    return rows


def sculpt_vibe(cohort=PRIMARY,percentile=50):
    rows=[HEADER.replace("# ","// "), 'requires [capability("capability.invoke")];']
    shell=body_parts(cohort,percentile)
    for key,rings in shell.items():
        rows.extend(loft_patch(key,rings,linear=len(rings)==2,samples=2 if QUICK_LATTICE else 3))
    tr,cran=calibration_profiles(cohort,percentile)
    rows.extend((loft("thoracoabdominal",tr,samples=2),loft("craniospinal",cran,samples=2 if QUICK_LATTICE else 3)))
    rows.append(assembly("assembled",[*shell,"thoracoabdominal","craniospinal"]))
    rows.append('let wall_mesh = capability.invoke("hypermedia.manifold.realize_instances", {instances: {prototype: assembled.mesh, points: [[0,0,0]]}});')
    return rows


def geometry_probe():
    rows=sculpt_vibe()
    rows.append(compile_mesh("wall","wall_mesh","axial-calibration-median"))
    geometry=ATTEMPT/"geometry"
    leaf=run_source(geometry,file_bank(rows,{"anatomy.10d":"wall"}))/"anatomy.10d"
    for key in ("anatomy","cuts"):
        if key=="cuts":
            continue
        preview=geometry/"preview"
        if not preview.exists():
            native(geometry,["preview","--asset",leaf,"--out",preview],geometry/"preview.log")
    return leaf


def geometry_gate():
    leaf=geometry_probe()
    shape=topology(leaf)
    crossings=proper_intersections(leaf)
    _,points,faces,_=mesh_data(leaf)
    surface=[tuple(points[i] for i in face) for face in faces]
    planes={"midsagittal-percentile-envelope":([1,0,0,0],0,"Exact prescribed midsagittal tissue and both cavities",False,"Retained source contours"),
            **PLANES}
    sections={name:cut_contours(surface,plane) for name,(plane,*_) in planes.items()}
    report={"asset":pin(leaf),"topology":shape,"crossings":crossings,"sections":sections}
    write_json(ATTEMPT/"geometry/geometry-gate.json",report,overwrite=True)
    assert shape["passClosed"] and not crossings["properCrossings"],(shape,crossings)
    counts={k:len(v["cavities"]) for k,v in sections.items()}
    assert counts=={"midsagittal-percentile-envelope":2,**{key:1 for key in PLANES}},counts
    components=sorted(g["signedVolumeMm3"] for g in shape["components"])
    assert len(components)==3 and components[0]<components[1]<0<components[2],components
    return report


if __name__=="__main__" and sys.argv[1:]==["probe"]:
    geometry_gate()

def catmull(a,b,c,d,t):
    return .5*(2*b+(-a+c)*t+(2*a-5*b+4*c-d)*t*t+(-a+3*b-3*c+d)*t*t*t)


def at_y(rings,y):
    index=next(i for i,(a,b) in enumerate(zip(rings,rings[1:])) if a[0][1]<=y<=b[0][1])
    supports=[rings[i] for i in (max(0,index-1),index,index+1,min(len(rings)-1,index+2))]
    lo,hi=0,1
    for _ in range(35):
        t=(lo+hi)/2
        if catmull(*(ring[0][1] for ring in supports),t)<y:
            lo=t
        else:
            hi=t
    return [[catmull(*axis,t) for axis in zip(*support)] for support in zip(*supports)]


def positive_ray_distance(polygon,z_origin,theta):
    dx,dz=cos(theta),sin(theta)
    hits=[]
    for a,b in zip(polygon,polygon[1:]+polygon[:1]):
        ax,az=a[0],a[2]-z_origin
        ux,uz=b[0]-a[0],b[2]-a[2]
        den=ux*dz-uz*dx
        if abs(den)<1e-12:
            continue
        j=(az*dx-ax*dz)/den
        if -1e-8<=j<=1+1e-8:
            r=(ax+j*ux)*dx+(az+j*uz)*dz
            if r>0:
                hits.append(r)
    return min(hits)


def depth_profiles(d,cohort=PRIMARY,percentile=50):
    m=measurements(cohort,percentile)
    outer=body_parts(cohort,percentile)["trunk"]
    inner=calibration_profiles(cohort,percentile)[0]
    profiles=[]
    minimum_gap=1
    for fraction in (.600,.617,.635,.655,.675,.695,.715,.732,.748):
        y=m["statureM"]*fraction
        a,b=at_y(inner,y),at_y(outer,y)
        z=sum(point[2] for point in a)/len(a)
        ring=[]
        for i in range(64):
            t=2*pi*i/64
            r0=positive_ray_distance(a,z,t)
            r1=positive_ray_distance(b,z,t)
            minimum_gap=min(minimum_gap,r1-r0)
            r=r0+d*(r1-r0)
            ring.append([r*cos(t),y,z+r*sin(t)])
        profiles.append(ring)
    return profiles,minimum_gap


def loft_signed_volume(points):
    samples=3
    sections=[]
    for i in range(len(points)-1):
        supports=[points[k] for k in (max(0,i-1),i,i+1,min(len(points)-1,i+2))]
        for j in range(samples):
            t=j/samples
            sections.append([tuple(catmull(*axis,t) for axis in zip(*p)) for p in zip(*supports)])
    sections.append(points[-1])
    def triangle(a,b,c):
        return dot(a,cross(b,c))/6
    volume=0
    for a,b in zip(sections,sections[1:]):
        for j in range(len(a)):
            k=(j+1)%len(a)
            volume+=triangle(a[j],b[j],b[k])+triangle(a[j],b[k],a[k])
    for ring,sign in ((sections[0],1),(sections[-1],-1)):
        center=tuple(sum(p[i] for p in ring)/len(ring) for i in range(3))
        volume+=sign*sum(triangle(center,a,b) for a,b in zip(ring,ring[1:]+ring[:1]))
    return volume


def liver_profiles(cohort,percentile):
    m=measurements(cohort,percentile)
    h=m["statureM"]
    tr,_=calibration_profiles(cohort,percentile)
    shape=[]
    centers=[]
    for f,fill in ((.608,.27),(.623,.66),(.646,.90),(.672,.98),(.697,1),(.715,.91),(.732,.72),(.746,.49),(.752,.22)):
        y=f*h
        reference=at_y(tr,y)
        center=sum(q[2] for q in reference)/len(reference)
        ring=[]
        for j in range(72):
            theta=2*pi*j/72
            width=positive_ray_distance(reference,center,theta)
            radial=width*fill*(.94-.07*cos(theta)+.06*cos(3*theta))
            ring.append([radial*cos(theta),y,center+radial*sin(theta)])
        shape.append(ring)
        centers.append(center)
    scale=sqrt(m["liverMl"]*1e-6/loft_signed_volume(shape))
    assert scale<.9
    # Scale X and Z around each ring's cavity axis. The fitted volume
    # changes by scale squared while the axial stations remain registered.
    return [[[x*scale,y,center+(z-center)*scale] for x,y,z in ring]
            for center,ring in zip(centers,shape)]


def native_liver_containment(envelope,liver):
    _,points,faces,_=mesh_data(envelope)
    _,vertices,_,_=mesh_data(liver)
    h=max(p[1] for p in points)
    bins=defaultdict(list)
    step=.015
    neighbors=defaultdict(set)
    for a,b,c in faces:
        neighbors[a].update((b,c))
        neighbors[b].update((a,c))
        neighbors[c].update((a,b))
    seed=min(neighbors,key=lambda i: abs(points[i][1]-.67*h)+abs(points[i][0])+.5*abs(points[i][2]-.05))
    todo=[seed]
    cavity={seed}
    for i in todo:
        new=neighbors[i]-cavity
        cavity.update(new)
        todo.extend(new)
    assert len(cavity)<2500 and min(points[i][1] for i in cavity)>.55*h
    for face in faces:
        if face[0] not in cavity:
            continue
        tri=tuple(points[i] for i in face)
        for x,y in product(*(range(int(min(p[i] for p in tri)//step),int(max(p[i] for p in tri)//step)+1) for i in (0,1))):
            bins[(x,y)].append(tri)
    registered=0
    min_gap=1
    for x,y,z in vertices:
        crossings=set()
        for a,b,c in bins[(int(x//step),int(y//step))]:
            ux,uy,uz=subtract(b,a)
            vx,vy,vz=subtract(c,a)
            den=ux*vy-uy*vx
            if abs(den)<1e-14:
                continue
            qx,qy=x-a[0],y-a[1]
            u=(qx*vy-qy*vx)/den
            v=(ux*qy-uy*qx)/den
            if min(u,v,1-u-v)>=-1e-9:
                crossings.add(round(a[2]+u*uz+v*vz-z,8))
        if len(crossings)>=2 and min(crossings)<0<max(crossings) and sum(d>0 for d in crossings)%2==1:
            registered+=1
            min_gap=min(min_gap,min(abs(d) for d in crossings))
    return {"registeredVertices":registered,"nativeLiverVertices":len(vertices),"minimumDirectionalClearanceM":min_gap,
            "method":"Positive-Z ray containment with the calibrated thoracoabdominal cavity native faces at each cast vertex."}


def variant_source(cohort,percentile):
    m=measurements(cohort,percentile)
    rows=sculpt_vibe(cohort,percentile)
    rows.append(loft("liver_ref",liver_profiles(cohort,percentile),samples=3))
    rows.append(compile_mesh("outline","wall_mesh",f"{cohort}-p{percentile:02d}"))
    rows.append(compile_mesh("liver","liver_ref",f"{cohort}-p{percentile:02d}-allometric-liver"))
    entries={"envelope.10d":"outline","liver.10d":"liver"}
    if cohort==PRIMARY and percentile==50:
        for dose in (20,50,80):
            rings,gap=depth_profiles(dose/100)
            assert gap>.015,gap
            key=f"radial_depth_{dose}"
            rows.append(loft(key,rings,caps=False,samples=3))
            rows.append(compile_mesh(key+"_asset",key,f"radial-depth-d{dose}"))
            entries[f"radial-depth-d{dose}.10d"]=key+"_asset"
    folder=ATTEMPT/"registered-variants"/cohort/f"p{percentile:02d}"
    export=run_source(folder,file_bank(rows,entries))
    envelope=topology(export/"envelope.10d")
    liver=topology(export/"liver.10d")
    assert envelope["passClosed"] and liver["passClosed"],(cohort,percentile,envelope,liver)
    assert len(envelope["components"])==3,(cohort,percentile,envelope)
    ymax=envelope["boundsM"][1][1]
    observed_liver=liver["components"][0]["signedVolumeMm3"]/1000
    fit=native_liver_containment(export/"envelope.10d",export/"liver.10d")
    assert fit["registeredVertices"]==fit["nativeLiverVertices"],(cohort,percentile,fit)
    assert abs(ymax-m["statureM"])<.0001 and abs(observed_liver/m["liverMl"]-1)<.007,(ymax,m,observed_liver)
    _,xyz,faces,_=mesh_data(export/"envelope.10d")
    contour=cut_contours([tuple(xyz[i] for i in tri) for tri in faces],[0,1,0,-.635*m["statureM"]])
    outside=max(contour["loops"],key=lambda row:row["areaMm2"])["planePointsM"]
    observed_waist=sum(hypot(x-u,z-v) for (x,z),(u,v) in zip(outside,outside[1:]+outside[:1]))
    assert abs(observed_waist-m["waistM"])<.0004,(cohort,percentile,observed_waist,m["waistM"])
    write_json(folder/"measurement.json",{"cohort":cohort,"stats":m,"envelope":pin(export/"envelope.10d"),
               "liver":pin(export/"liver.10d"),"observedNativeStatureM":ymax,"observedNativeWaistM":observed_waist,
               "observedNativeLiverMl":observed_liver,"closedEnvelopeAndLiver":True,"liverRegistration":fit,
               "outerAndTwoNegativeCavityVolumesMm3":[g["signedVolumeMm3"] for g in envelope["components"]]},overwrite=True)
    return folder,entries


if __name__=="__main__" and sys.argv[1:2]==["variant"]:
    variant_source(sys.argv[2],int(sys.argv[3]))

def element_graph():
    rows=[prefixes(),f'<{ASSET_IRI}> a a:AnthropometricCalibration ; rdfs:label "Human adult and developmental anthropometric allometric reference calibration" ; '
          f'dct:creator "Timothy Charles Holborn" ; dct:rights "{RIGHTS}" ; dct:license <{LICENSE_IRI}> ; a:modelScope {quote(MODEL_SCOPE)} .',
          f'<{WALL}> a a:AnatomicalPart ; a:partOf <{ASSET_IRI}> .',
          f'<{CAVITIES[0]}> a a:CalibrationCavity ; a:partOf <{WALL}> ; rdfs:label "Thoracoabdominal calibration lumen" .',
          f'<{CAVITIES[1]}> a a:CalibrationCavity ; a:partOf <{WALL}> ; rdfs:label "Craniospinal calibration lumen" .',
          f'<{ASSET_IRI}#allometric-liver-reference> a a:AnatomicalPart ; a:partOf <{ASSET_IRI}> .',
          f'<{ASSET_IRI}#continuous-radial-depth> a a:CalibrationCoordinate ; a:partOf <{ASSET_IRI}> ; '
          'a:minimumDepth "0" ; a:maximumDepth "1" ; '
          'a:coordinateEquation "r(d)=r_inner+d(r_outer-r_inner); r_outer greater than r_inner; d in [0,1]" .']
    for _,iri,_,part in ONTOLOGY:
        rows.append(f'<{ASSET_IRI}#{part}> skos:closeMatch <{iri}> .')
    for cohort,(h,w,m,ages,_) in COHORTS.items():
        for numeric,p in enumerate(PERCENTILES):
            iri=f"<{ASSET_IRI}#{cohort}-p{p:02d}>"
            rows.extend([f'{iri} a a:PercentileFixture ; a:partOf <{ASSET_IRI}> ; a:cohort "{cohort}" ; '
                         f'a:sex "Female" ; a:ageMinimumYears "{ages[0]}" ; a:ageMaximumYears "{ages[1]}" ; '
                         f'a:percentile "{p}" ; a:heightM "{h[numeric]:.3f}" ; a:waistM "{w[numeric]:.3f}" ; a:massKg "{m[numeric]}" ; '
                         f'a:liverVolumeMl "{measurements(cohort,p)["liverMl"]:.4f}" ; dct:source <{CDC}>, <{URATA}>, <{MOSTELLER}> .',
                         f'{iri} a:percentileMeaning "Separate surveyed marginal quantiles paired synthetically. Liver volume is model-derived from BSA." .'])
    for name,(plane,index,label,_,reason) in PLANES.items():
        roster="midsagittal-percentile-envelope" if name.startswith("para") else name
        rows.append(f'<{ASSET_IRI}#section-{name}> a a:NativeSection ; a:partOf <{ASSET_IRI}> ; '
                    f'a:sectionKey "{name}" ; a:rosterPlane "{roster}" ; rdfs:label {quote(label)} ; '
                    f'a:sectionWall <{WALL}> ; a:sectionLumen <{CAVITIES[index]}> ; '
                    f'a:plane {quote(json.dumps(plane))} ; a:offsetM "{-plane[3]:.7f}" ; a:angleDegrees "0" ; a:reason {quote(reason)} .')
    rows.extend([f'<{ASSET_IRI}#section-midsagittal-percentile-envelope> a a:MeasuredDualCavityContour ; a:partOf <{ASSET_IRI}> ; '
                 f'a:alternateNativePick <{ASSET_IRI}#section-parasagittal-thoracoabdominal-envelope> ; a:plane "[1, 0, 0, 0]" ; a:reason {quote(ADJUDICATION)} .',
                 f'<{ASSET_IRI}#continuous-scaling> a a:CalibrationLaw ; a:partOf <{ASSET_IRI}> ; '
                  'a:function "Within an age band interpolate each NHANES metric piecewise linearly between published P05, P50 and P95 knots. Each native sample is reconstructed from that metric tuple." .'])
    for uri,summary in REFERENCES.items():
        rows.append(f'<{ASSET_IRI}> dct:source <{uri}> . <{uri}> rdfs:comment {quote(summary)} .')
    return "\n".join(rows)+"\n"


def split_vibe(index,with_scaling=True,local_secondary=False):
    rows=sculpt_vibe()
    mesh="wall_mesh"
    if local_secondary:
        assert index==1
        rows.append('let crop = capability.invoke("hypermedia.manifold.bisect_plane", '
                    '{mesh: wall_mesh, plane_origin: [0,1.289,0], plane_normal: [0,1,0], '
                    'clear_outer: false, clear_inner: true, fill_cap: true});')
        rows.append('let cranial_window = capability.invoke("hypermedia.manifold.realize_instances", '
                    '{instances: {prototype: crop, points: [[0,0,0]]}});')
        mesh="cranial_window"
    key=CAVITIES[index].split("#")[1]
    rows.append(f'''let sealed = capability.invoke("hypermedia.manifold.seal_sdf_brick_10d", {{
        mesh: {mesh}, entity_iri: "{ASSET_IRI}", wall_iri: "{WALL}", lumen_iri: "{CAVITIES[index]}",
        resolution: {(56,48)[index]}, padding: 0.003, narrow_band_voxels: 4.0
    }});''')
    entries={f"{key}.10d":"sealed.asset",f"{key}.sdfb":"sealed.field"}
    for name,(plane,kind,*_) in PLANES.items():
        if index!=kind:
            continue
        var=name.replace("-","_")
        rows.append(f'''let {var} = capability.invoke("hypermedia.manifold.configure_interactive_cutaway", {{
            source: sealed.asset, plane_abcd: {json.dumps(plane)}
        }});''')
        entries[f"sections/{name}.json"]=var+".descriptor"
    if index==0:
        root=ASSET_IRI+"#anthropometric-plumb-root"
        names=(root,*CAVITIES,ASSET_IRI+"#pelvic-calibration-station",ASSET_IRI+"#trunk-waist-calibration-station",
               ASSET_IRI+"#shoulder-calibration-station",ASSET_IRI+"#crown-calibration-station")
        lengths=(1.633,.384,.324,.810,.228,.228,.368)
        joints=[]
        for i,(iri,length) in enumerate(zip(names,lengths)):
            parent="" if not i else f"parent: {0 if i<=3 else i-1},"
            joints.append(f'''{{iri: "{iri}", {parent}
                swing_twist_rad: [0,0,0,0],
                solver_regime: 0, cortical_bmd_mg_cm3: 0, trabecular_bv_tv: 0,
                bone_length_m: {length}, segment_mass_kg: 0, epistemic_tier: 6, observation_method: 0,
                confidence_q8: 128, flags: 0, provenance_assertion_idx: 0}}''')
        scaling=""
        if with_scaling:
            leaf=ATTEMPT/"geometry/export/anatomy.10d"
            count=identity_from_10d(leaf)["mesh_vertex_count"]
            scaling=', ssm_basis: {taxon_iri: "http://purl.obolibrary.org/obo/NCBITaxon_9606", '+f'target_vertex_count: {count}, '+(
                'modes: [{mode_id: 1, eigenvalue: 1.0, min_sigma: -1.0, max_sigma: 1.0},'
                ' {mode_id: 2, eigenvalue: 1.0, min_sigma: -1.0, max_sigma: 1.0}]}')
        rows.append('let rigged = capability.invoke("hypermedia.kinetics.compile_skl2_rig",'
                    ' {source: sealed.asset, joints: ['+",".join(joints)+']'+scaling+'});')
        entries.update({f"{SLUG}.10d":"rigged.container_10d",f"{SLUG}.sdfb":"sealed.field"})
    return file_bank(rows,entries),entries


def split_pass(index,with_scaling=True,local_secondary=False):
    run_name="sections-local" if local_secondary else "sections-ssm" if index==0 and with_scaling else "sections"
    folder=ATTEMPT/run_name/CAVITIES[index].split("#")[1]
    vibe,entries=split_vibe(index,with_scaling,local_secondary)
    export=run_source(folder,vibe)
    return folder,[(name,export/name) for name in entries]


if __name__=="__main__" and sys.argv[1:2]==["field"]:
    split_pass(int(sys.argv[2]),local_secondary=len(sys.argv)>3)

def signed_connectivity(path,local=False):
    origin,step,scale,size,values=field_read(path)
    deltas=[tuple(sign*v for v in step) for sign in (-1,1) for step in (
        (1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1))]
    def nearest(p):
        return tuple(round((x-a)/b) for x,a,b in zip(p,origin,step))
    def signed(i):
        return values.get(i,32767*scale)
    anchors=((0,1.05,.027),(0,1.51,-.021))
    selected=[nearest(a) for a in anchors]
    tests=(1,) if local else (0,1)
    records=[]
    for i in tests:
        start=selected[i]
        assert signed(start)>0
        queue=[start]
        found={start}
        for node in queue:
            for direction in deltas:
                following=tuple(a+b for a,b in zip(node,direction))
                if following not in found and all(0<=a<b for a,b in zip(following,size)) and signed(following)>0:
                    found.add(following)
                    queue.append(following)
        assert local or selected[1-i] not in found
        assert not any(any(a in (0,b-1) for a,b in zip(node,size)) for node in found),(path,i,len(found))
        records.append({"cavity":CAVITIES[i],"seedWorldM":anchors[i],"seedNode":start,
                        "positiveNodes":len(found),"leaksExterior":False,"reachesOtherCavity":False,
                        "worldBoundsM":[[origin[j]+extreme(node[j] for node in found)*step[j] for j in range(3)] for extreme in (min,max)]})
    return {"field":pin(path),"resolution":size,"originM":origin,"spacingM":step,
            "neighborhood":"14 tetrahedral edges, including signed aligned diagonals","components":records}


def exact_dissection():
    rows=sculpt_vibe()
    rows.append('let midsagittal = capability.invoke("hypermedia.manifold.bisect_plane", '
                '{mesh: wall_mesh, plane_origin: [0,0,0], plane_normal: [1,0,0], clear_outer: true, fill_cap: false});')
    rows.append(compile_mesh("dissection","midsagittal","exact-midsagittal-dissection"))
    folder=ATTEMPT/"exact-midsagittal"
    export=run_source(folder,file_bank(rows,{"exact-midsagittal.10d":"dissection"}))
    preview=folder/"preview"
    if not preview.exists():
        native(folder,["preview","--asset",export/"exact-midsagittal.10d","--out",preview],folder/"preview.log")
    return folder,export/"exact-midsagittal.10d"


def continuity_gate():
    age_tracks={}
    for cohort in COHORTS:
        rows=[measurements(cohort,5+i/2) for i in range(181)]
        metrics=("statureM","waistM","massKg","liverMl")
        assert all(all(b[key]>a[key] for a,b in zip(rows,rows[1:])) for key in metrics)
        age_tracks[cohort]={"stepsChecked":len(rows),"modes":["stature","waist"],
                            "marginalBoundaries":[rows[i] for i in (0,45,90,135,180)],
                            "maximumStep":{m:max(b[m]-a[m] for a,b in zip(rows,rows[1:])) for m in metrics}}
    pcts=(0,.12,.2,.37,.5,.66,.8,.94,1)
    depths=[(d,*depth_profiles(d)) for d in pcts]
    radial_gap=min(g for _,_,g in depths)
    stack=[rings for _,rings,_ in depths]
    error=0
    for d,lev,_ in depths:
        for outside,inside,med in zip(stack[-1],stack[0],lev):
            for b,a,x in zip(outside,inside,med):
                expected=[a1+d*(b1-a1) for a1,b1 in zip(a,b)]
                error=max(error,max(abs(i-j) for i,j in zip(expected,x)))
    assert radial_gap>.015 and error<1e-12
    output=ATTEMPT/"continuity-gate.json"
    write_json(output,{"ageBandControls":age_tracks,"continuousPercentileDomain":[5,95],
                       "radialDepthDomain":[0,1],"checkedDepths":pcts,"profileRaysPerDepth":9*64,
                       "minimumInterfaceToSkinGapM":radial_gap,"maxLinearInterpolationResidualM":error,
                       "radialDepthMeasure":"Within the median adult trunk, d is normalized radial distance from the calibration lumen interface to the skin."},overwrite=True)
    return output


def produce_overlay(assets):
    run=CANONICAL
    bindings=[]
    for index in range(2):
        folder,entries=split_pass(index,local_secondary=LOCAL_SECONDARY and index==1)
        bindings.extend((key,Path(key).suffix[1:],source) for key,source in entries)
        bindings.append((f"authoring/cavity-pass-{index}.vibe","vibe",folder/"source.vibe"))
    folder,dissection=exact_dissection()
    bindings.extend([("details/exact-midsagittal.10d","10d",dissection),
                     ("authoring/exact-midsagittal.vibe","vibe",folder/"source.vibe")])
    for cohort in COHORTS:
        for p in PERCENTILES:
            folder,entries=variant_source(cohort,p)
            prefix=f"reference/{cohort}/p{p:02d}/"
            bindings.extend((prefix+name,"10d",folder/"export"/name) for name in entries)
            bindings.append((prefix+"source.vibe","vibe",folder/"source.vibe"))
            bindings.append((prefix+"measurement.json","json",folder/"measurement.json"))
    measurements_gate=continuity_gate()
    bindings.append(("reference/continuity-gate.json","json",measurements_gate))
    for name in assets+["element.q42",f"{SLUG}.q42","source-register.json","semantic-parity.json"]:
        kind={"manifest.q42.yaml":"yaml","species.md":"md"}.get(name,Path(name).suffix[1:])
        bindings.append((name,kind,run/name))
    rows=[]
    args=[]
    for i,(key,kind,source) in enumerate(bindings):
        handle=f"member-{i}"
        args+=["--input",handle,kind,source]
        rows.append(f'{{key: "{key}", kind: "{kind}", input: "{handle}"}}')
    packed=HEADER.replace("# ","// ")+"let mut asset = {files: [\n"+",\n".join(rows)+"\n]};\n"
    source=run/"repack.vibe"
    write_text(source,packed)
    preflight(source.read_text(encoding="utf8"))
    hmc=run/(SLUG+".hmc")
    export=run/"export"
    if not hmc.exists():
        native(run,["produce","--profile","files","--quality-profile","production16","--source",source,
                    "--out",hmc,"--export-dir",export,"--present",run/(SLUG+".html"),*args],run/"produce.log")
    verified=verify_hmc_members(hmc,export,[key for key,*_ in bindings])
    write_json(run/"hmc-member-sha256.json",{"bundle":pin(hmc),"members":verified})
    return hmc,export/(SLUG+".10d"),export/(SLUG+".sdfb")


def collect_metrology(leaf):
    export=CANONICAL/"export"
    sources=[export/(iri.split("#")[1]+".10d") for iri in CAVITIES]
    geometry=ATTEMPT/"geometry"
    primary_paths=(leaf,sources[0],geometry/"export/anatomy.10d",export/f"reference/{PRIMARY}/p50/envelope.10d")
    hashes={str(p):sha256(section_bytes(p,1)).hexdigest() for p in primary_paths}
    assert len(set(hashes.values()))==1,hashes
    secondary=sources[1]
    section_hash=sha256(section_bytes(secondary,1)).hexdigest()
    if LOCAL_SECONDARY:
        secondary_fit=compare_registered_secondary(leaf,secondary)
    else:
        assert section_hash in hashes.values()
        secondary_fit=None
    fields=[signed_connectivity(export/(iri.split("#")[1]+".sdfb"),local=LOCAL_SECONDARY and i==1)
            for i,iri in enumerate(CAVITIES)]
    assert sha(export/(SLUG+".sdfb"))==sha(export/(CAVITIES[0].split("#")[1]+".sdfb"))
    report=json.loads((geometry/"geometry-gate.json").read_text(encoding="utf8"))
    return {"sameWallMesh":not LOCAL_SECONDARY,"primaryWallMeshUnchanged":True,"sourceMeshSha256":hashes,
            "secondaryMeshSha256":section_hash,"localSecondaryRegistration":secondary_fit,"fieldConnectivity":fields,"nativeMesh":topology(leaf),
            "planeContours":report["sections"],"crossings":report["crossings"],
            "surveyPopulationScope":MODEL_SCOPE,"sectionAdjudication":ADJUDICATION}


def build_canonical():
    hmc,leaf,field=produce_overlay(prepare_overlay(confirm_identity()))
    cavity_iri_gate(CANONICAL,leaf)
    metrics=collect_metrology(leaf)
    write_json(CANONICAL/"topology-and-openings.json",metrics)
    reopen_overlay(CANONICAL,hmc)
    preview_overlay(CANONICAL,hmc,leaf)
    verify_overlay(CANONICAL)
    validate_overlay(CANONICAL,leaf,metrics)




def write_handoff():
    run=CANONICAL
    export=run/"export"
    hmc=run/(SLUG+".hmc")
    leaf=export/(SLUG+".10d")
    field=export/(SLUG+".sdfb")
    strict=run/"strict"/hmc.name
    gate=json.loads((run/"cavity-iri-gate.json").read_text(encoding="utf8"))
    checks=json.loads((run/"verify-outputs.log").read_text(encoding="utf8"))
    model=json.loads((run/"native-model-validation-receipt.json").read_text(encoding="utf8"))["nativeMcpValidation"]
    metrics=json.loads((run/"topology-and-openings.json").read_text(encoding="utf8"))
    semantic=json.loads((run/"semantic-parity.json").read_text(encoding="utf8"))
    member_hashes=json.loads((run/"hmc-member-sha256.json").read_text(encoding="utf8"))["members"]
    identity=identity_from_10d(leaf)
    assert identity["mesh_triangle_count"]>=4500 and gate["pass"] and not identity["has_aref"]
    assert all(identity[k] for k in ("has_holo","has_sdfb","has_cbld","has_skl2"))
    assert checks["overall_technical_status"]=="pass" and semantic["parity"]
    assert model["status"]=="pass" and model["shacl_extension_validation"]["conforms"]
    assert sha(hmc)==sha(strict)
    skeleton=section_bytes(leaf,16)
    ssm_headers,ssm_modes=unpack_from("<HH",skeleton,16)
    assert (ssm_headers,ssm_modes)==(1,2),(ssm_headers,ssm_modes)
    names=("front-view-assumed.png","side-view-assumed.png","three-quarter-view-assumed.png")
    exact=[ATTEMPT/"exact-midsagittal/preview"/name for name in names]
    native_previews=[run/"preview"/name for name in names]
    supplements=[ATTEMPT/"registered-variants"/cohort/"p50/preview/front-view-assumed.png" for cohort in COHORTS]
    canonical_keys=[key for key in member_hashes]
    exported=[export/key.removeprefix("outputs/") for key in canonical_keys]
    diagnostics=[run/key for key in (
        "topology-and-openings.json","cavity-iri-gate.json","verify-outputs.log","strict-reopen.log",
        "validate-model.log","model-parameter-ledger.json","native-model-validation-receipt.json",
        "hmc-member-sha256.json","repack.vibe","preview/review-receipt.json")]
    diagnostics.extend((ATTEMPT/"geometry/geometry-gate.json",ATTEMPT/"geometry/export/anatomy.10d"))
    fixtures={}
    for cohort in COHORTS:
        fixtures[cohort]=[json.loads((export/f"reference/{cohort}/p{p:02d}/measurement.json").read_text(encoding="utf8")) for p in PERCENTILES]
    doc={"schema":"qualia.anatomy.producer-handoff/v1","wave":66,"job":JOB,"jobIds":[JOB],"assetId":ASSET_IRI,
         "canonicalRoot":run.as_posix(),"packageRoot":HERE.as_posix(),"candidateRun":RUN,"producer":PRODUCER,
         "inspect10d":identity,"reopenMatch":True,"cavityIriGate":gate,"sameWallMesh":metrics["sameWallMesh"],
         "localSecondaryRegistration":metrics["localSecondaryRegistration"],"modelValidationStatus":model["status"],"nativeVerificationStatus":checks["overall_technical_status"],
         "adjudication":ADJUDICATION,"synth":pin(SYNTH,SYNTH_SHA),
         "scopeObservations":{
            "sectionGeometry":{key:row["cavities"] for key,row in metrics["planeContours"].items()},
            "nineNativeFixtures":fixtures,
            "liverAllometry":"Nine native volume-matched supplemental casts inside matching thoracoabdominal fixtures. Area and volume are model geometry, with BSA reference inputs from independent marginal survey rows.",
            "percentileContinuity":"Piecewise-linear continuous percentile interpolation at fixed age-band stratum; 181 evaluations per stratum. Cohort transition is outside the model.",
            "depthCalibration":"Three registered adult median iso-coordinate surfaces supplement a continuously defined analytic trunk depth map.",
            "nativeScalingRig":{"jointCount":gate["jointCount"],"ssmHeaders":ssm_headers,"ssmModes":ssm_modes,
                "scope":"SKL2 calibration anchors and two bounded modeled scaling channels. The authoring law samples arbitrary percentiles; packaged surfaces are explicit native fixtures."},
            "visual":"Native front, side and oblique renderings show calf, knee, upper thigh, hip, abdomen, chest, shoulder, neck and cranial envelope. Mild tessellation faceting near the neck has no effect on surveyed calibration anchors.",
         },
         "openScope":[MODEL_SCOPE,"No clinical eligibility, population-enclosure coverage or physiologic validation is inferred."],
         "artifacts":[pin(path) for path in [HERE/"author.py",hmc,strict,*native_previews,*exact,*supplements,*exported,*diagnostics]]}
    path=HERE/"producer-handoff.json"
    write_json(path,doc)
    assert path.stat().st_size>=2000
    return pin(path)


if __name__=="__main__" and sys.argv[1:]==["handoff"]:
    print(write_handoff())

def grid_preflight(resolution):
    leaf=ATTEMPT/"geometry/export/anatomy.10d"
    _,points,faces,bounds=mesh_data(leaf)
    origin=[a-.003 for a in bounds[0]]
    step=[(b+.003-a)/(resolution-1) for a,b in zip(origin,bounds[1])]
    face_bins=defaultdict(list)
    for f in faces:
        tri=tuple(points[i] for i in f)
        limits=[]
        for axis in (0,1):
            lo=min(x[axis] for x in tri)
            hi=max(x[axis] for x in tri)
            a=max(0,int((lo-origin[axis])/step[axis]))
            b=min(resolution-1,1+int((hi-origin[axis])/step[axis]))
            limits.append(range(a,b+1))
        for cell in product(*limits):
            face_bins[cell].append(tri)
    outside=set()
    for ix,iy in product(range(resolution),repeat=2):
        x,y=origin[0]+ix*step[0],origin[1]+iy*step[1]
        hits=set()
        for a,b,c in face_bins[(ix,iy)]:
            ux,uy,uz=subtract(b,a)
            vx,vy,vz=subtract(c,a)
            d=ux*vy-uy*vx
            if abs(d)<1e-14:
                continue
            qx,qy=x-a[0],y-a[1]
            u=(qx*vy-qy*vx)/d
            v=(ux*qy-uy*qx)/d
            if min(u,v,1-u-v)>=-1e-10:
                hits.add(round(a[2]+u*uz+v*vz,10))
        for iz in range(resolution):
            scan=origin[2]+iz*step[2]
            if sum(z>scan for z in hits)%2==0:
                outside.add((ix,iy,iz))
    deltas=[tuple(s*j for j in d) for s in (1,-1) for d in
            ((1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1))]
    anchors=((0,1.05,.027),(0,1.51,-.021))
    nodes=[tuple(round((q-a)/d) for q,a,d in zip(p,origin,step)) for p in anchors]
    result=[]
    for i,start in enumerate(nodes):
        assert start in outside,(start,"predicted negative")
        visited={start:None}
        queue=[start]
        boundary=None
        for current in queue:
            if any(k in (0,resolution-1) for k in current):
                boundary=current
                break
            for d in deltas:
                other=tuple(x+y for x,y in zip(current,d))
                if other in outside and other not in visited:
                    visited[other]=current
                    queue.append(other)
        trace=[]
        point=boundary
        while point is not None:
            trace.append(tuple(a+i*d for a,i,d in zip(origin,point,step)))
            point=visited[point]
        result.append({"cavity":CAVITIES[i],"base":anchors[i],"reachesExterior":boundary is not None,
                       "reachesOtherCavity":nodes[1-i] in visited,"positiveNodeCountSearched":len(visited),
                       "exteriorTraceM":trace[::-1]})
    path=ATTEMPT/f"geometry/grid-preflight-{resolution}.json"
    write_json(path,{"fieldResolution":resolution,"meshSource":pin(leaf),"predictionFromNativeTriangles":result},overwrite=True)
    return result


if __name__=="__main__" and sys.argv[1:2]==["grid-preflight"]:
    for n in (48,56):
        print(n,grid_preflight(n),flush=True)

def compare_registered_secondary(primary,secondary):
    _,a,af,_=mesh_data(primary)
    _,b,bf,_=mesh_data(secondary)
    registered=defaultdict(list)
    tolerance=.00007
    for point in a:
        if point[1]>1.289-tolerance:
            cell=tuple(int(x//tolerance) for x in point)
            registered[cell].append(point)
    tested=0
    maximum=0
    for p in b:
        if p[1]<1.289+tolerance:
            continue
        cell=tuple(int(x//tolerance) for x in p)
        nearest=min(max(abs(x-y) for x,y in zip(p,q)) for d in product((-1,0,1),repeat=3)
                    for q in registered[tuple(i+j for i,j in zip(cell,d))])
        tested+=1
        maximum=max(maximum,nearest)
    shape=topology(secondary)
    assert shape["passClosed"] and len(shape["components"])==2,shape
    assert tested>0 and maximum<tolerance,maximum
    plane=PLANES["coronal-allometric-variation"][0]
    def target(mesh,faces):
        result=cut_contours([tuple(mesh[i] for i in tri) for tri in faces],plane)
        same=result["cavities"]
        assert len(same)==1,same
        return same[0]
    original,local=target(a,af),target(b,bf)
    ratio=local["areaMm2"]/original["areaMm2"]
    center_delta=max(abs(t-u) for t,u in zip(local["centroidM"],original["centroidM"]))
    assert abs(ratio-1)<.004 and center_delta<.00012,(ratio,center_delta)
    return {"fullPrimary":pin(primary),"localSecondary":pin(secondary),"nativeCropWorldY_M":1.289,
            "registeredVerticesAboveCrop":tested,"maximumAxisDiscrepancyM":maximum,"quantizationToleranceM":tolerance,
            "nativeTopology":shape,"fullCraniospinalContour":original,"localCraniospinalContour":local,
            "relativeContourArea":ratio,"contourCentroidDifferenceM":center_delta,
            "method":"Native same-frame bisect below the complete craniospinal wall, followed by vertex weld. Original and local cutter mesh coordinates and coronal contours agree within quantization."}


if __name__=="__main__" and sys.argv[1:]==["assemble"]:
    build_canonical()
