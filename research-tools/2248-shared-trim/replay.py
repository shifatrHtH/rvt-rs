"""Compare per-carrier topology for the public Revit 2026 Basic MEP doors."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
from itertools import product
from pathlib import Path
import json
import os
import struct
import subprocess

FIXTURE_SHA256 = '37127cf55f7488f16124c6149c0d46e974faf64fe1a87d541149c8715f3ead94'
REVISION = '9dbe86ed298e63bdb4f9e82da1552bed3f9545da'
IDS = Path(__file__).with_name('public-door-ids.txt')


def sha256(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def rows(data):
    return {row['id']: row for row in map(json.loads, data.splitlines())}


def run(probe, model, ids, directory, shared):
    directory.mkdir()
    env = {key: os.environ[key] for key in ('PATH', 'SystemRoot', 'TMPDIR', 'TEMP', 'LANG') if key in os.environ}
    env.update(RVT_MESH_WORKERS='1', RVT_LOCAL_TRIM_MESH_OUT=str(directory))
    if shared:
        env['RVT_LOCAL_UNIFIED_SHARED_TRIM'] = '1'
    with (directory / 'rows.ndjson').open('wb') as stdout:
        subprocess.run([probe, model, *map(str, ids)], stdout=stdout, env=env, check=True, timeout=180)
    return rows((directory / 'rows.ndjson').read_text())


def geometry(directory, element):
    vertices = list(struct.iter_unpack('<3d', (directory / f'{element}.f64').read_bytes()))
    triangles = list(struct.iter_unpack('<3I', (directory / f'{element}.u32').read_bytes()))
    ledger = json.loads((directory / f'{element}.ledger.json').read_bytes())
    carriers = {}
    cursor = 0
    for face in ledger:
        carrier = (face['source_owner'], face['carrier'])
        end = cursor + face['triangles']
        carriers.setdefault(carrier, []).extend(triangles[cursor:end])
        cursor = end
    assert cursor == len(triangles)
    return vertices, carriers


def topology(vertices, triangles):
    use = Counter()
    direction = Counter()
    degenerate = 0
    for indices in triangles:
        a, b, c = (vertices[i] for i in indices)
        if a == b or b == c or c == a:
            degenerate += 1
            continue
        for start, end in ((a, b), (b, c), (c, a)):
            edge = (start, end) if start < end else (end, start)
            use[edge] += 1
            direction[edge] += 1 if start < end else -1
    return (
        sum(count == 1 for count in use.values()),
        sum(count > 2 for count in use.values()),
        sum(count == 2 and direction[edge] != 0 for edge, count in use.items()),
        degenerate,
    )


def check_arm(directory, by_id):
    grids = list(product((1e-7, 1e-9, 1e-10), product((0., .5), repeat=3)))
    closed = [0] * len(grids)
    totals = [[0, 0, 0, 0] for _ in grids]
    carrier_count = 0
    for element, row in by_id.items():
        vertices, carriers = geometry(directory, element)
        assert sum(map(len, carriers.values())) == row['triangles']
        carrier_count += len(carriers)
        origin = vertices[0]
        for i, (weld, shift) in enumerate(grids):
            welded = [tuple(round((p - q) / weld + delta) for p, q, delta in zip(vertex, origin, shift))
                      for vertex in vertices]
            for triangles in carriers.values():
                counts = topology(welded, triangles)
                closed[i] += not any(counts)
                for j, count in enumerate(counts):
                    totals[i][j] += count
    return {
        'owners': len(by_id),
        'triangles': sum(row['triangles'] for row in by_id.values()),
        'carriers': carrier_count,
        'closedAtEveryGrid': min(closed),
        'gridCount': len(grids),
        'maxCarrierEdgeOrTriangleIssues': dict(zip(
            ('oneSided', 'nonmanifold', 'winding', 'degenerate'), map(max, zip(*totals))
        )),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('probe', type=Path)
    parser.add_argument('public_model', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--exact-baseline', type=Path,
                        help='Optional NDJSON from the unmodified #2248 reader')
    args = parser.parse_args()
    probe, model, output = (path.resolve() for path in (args.probe, args.public_model, args.output))
    assert sha256(model) == FIXTURE_SHA256, 'replay requires the pinned public save'
    ids = list(map(int, IDS.read_text().split()))
    assert len(set(ids)) == len(ids) == 17
    output.mkdir(parents=True, exist_ok=True)
    baseline = run(probe, model, ids, output / 'baseline', shared=False)
    candidate = run(probe, model, ids, output / 'candidate', shared=True)
    repeat = run(probe, model, ids, output / 'repeat', shared=True)
    for arm in (baseline, candidate, repeat):
        assert set(arm) == set(ids)
        assert all(row['triangles'] > 0 and not row['unbounded'] and not row['diagnostics'] for row in arm.values())
    if args.exact_baseline:
        assert baseline == rows(args.exact_baseline.read_text()), 'disabled arm changed upstream geometry'
    assert candidate == repeat, 'enabled arm did not reproduce'
    for element in ids:
        for extension in ('f64', 'u32', 'ledger.json'):
            name = f'{element}.{extension}'
            assert sha256(output / 'candidate' / name) == sha256(output / 'repeat' / name)
    receipt = {
        'baseRevision': REVISION,
        'fixtureSha256': FIXTURE_SHA256,
        'probeSha256': sha256(probe),
        'baselineMatchesUnmodified': bool(args.exact_baseline),
        'repeatIdentical': True,
        'baseline': check_arm(output / 'baseline', baseline),
        'candidate': check_arm(output / 'candidate', candidate),
    }
    print(json.dumps(receipt, indent=2))
    (output / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    assert receipt['baseline']['closedAtEveryGrid'] == 40
    assert receipt['candidate']['closedAtEveryGrid'] == receipt['candidate']['carriers'] == 57
    assert not any(receipt['candidate']['maxCarrierEdgeOrTriangleIssues'].values())


if __name__ == '__main__':
    main()
