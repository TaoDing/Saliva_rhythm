#!/usr/bin/env python3
"""Check or execute one panel file in an isolated copy of its required inputs."""
from __future__ import annotations

import argparse
import ast
import datetime as dt
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
AVAILABLE = {'plotting_code', 'related_version', 'original_image_assets'}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=True, indent=2) + '\n')

def executable(name):
    return shutil.which(name) or (str(Path(name).resolve()) if Path(name).is_file() else None)

def r_probe(program, files, packages):
    info = {'available': bool(program), 'syntax': {}, 'packages': {}}
    if not program or not (files or packages):
        return info
    with tempfile.TemporaryDirectory(prefix='panel_check_') as tmp:
        folder = Path(tmp)
        (folder/'files.txt').write_text('\n'.join(map(str, files)) + '\n')
        (folder/'packages.txt').write_text('\n'.join(packages) + '\n')
        code = '''a <- commandArgs(TRUE)
cat("VERSION\\t", as.character(getRversion()), "\\n", sep="")
for (f in readLines(a[1],warn=FALSE)) if(nzchar(f)) {
 v <- tryCatch({parse(file=f); "OK"}, error=function(e) conditionMessage(e))
 cat("FILE\\t", f, "\\t", gsub("[\\r\\n\\t]", " ", v), "\\n", sep="")
}
for (p in readLines(a[2],warn=FALSE)) if(nzchar(p)) {
 v <- if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING"
 cat("PACKAGE\\t", p, "\\t", v, "\\n", sep="")
}
'''
        q = subprocess.run([program, '-e', code, str(folder/'files.txt'), str(folder/'packages.txt')],
                           capture_output=True, text=True, timeout=180)
    info.update(returncode=q.returncode, stderr=q.stderr.strip())
    for line in q.stdout.splitlines():
        fields = line.split('\t', 2)
        if fields[0] == 'VERSION' and len(fields) > 1:
            info['version'] = fields[1]
        if len(fields) == 3 and fields[0] in ['FILE', 'PACKAGE']:
            info['syntax' if fields[0] == 'FILE' else 'packages'][fields[1]] = fields[2]
    return info

def python_imports(text):
    result = set()
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.Import):
            result.update(x.name.split('.')[0] for x in node.names)
        if isinstance(node, ast.ImportFrom) and node.module:
            result.add(node.module.split('.')[0])
    return result

def check(manifest, panels, project, rscript, node):
    files = {}
    for p in panels:
        files[p['code']] = p['sha256']
        for key in p['helpers']:
            h = manifest['helpers'][key]
            files[h['file']] = h['sha256']
    text = {f: (HERE/f).read_text() for f in files if (HERE/f).is_file()}
    rfiles = [HERE/f for f in files if Path(f).suffix == '.R']
    rpackages = set()
    for f, body in text.items():
        if Path(f).suffix == '.R':
            rpackages.update(re.findall(r'(?:library|require)\s*\(\s*[\'"]?([A-Za-z][\w.]*)', body))
            rpackages.update(re.findall(r'\b([A-Za-z][\w.]*)::', body))
    r = r_probe(rscript, rfiles, sorted(rpackages))
    syntax = {}
    for f in files:
        path = HERE/f
        try:
            if not path.is_file():
                syntax[f] = 'FILE_MISSING'
            elif path.suffix == '.py':
                ast.parse(text[f]); syntax[f] = 'OK'
            elif path.suffix == '.R':
                syntax[f] = r['syntax'].get(str(path), 'R_UNAVAILABLE')
            elif path.suffix == '.js':
                if not node:
                    syntax[f] = 'NODE_UNAVAILABLE'
                else:
                    q = subprocess.run([node, '--check', str(path)], capture_output=True, text=True, timeout=30)
                    syntax[f] = 'OK' if q.returncode == 0 else q.stderr.strip()
        except Exception as error:
            syntax[f] = str(error)
    sharp = False
    if node and any(Path(f).suffix == '.js' for f in files):
        q = subprocess.run([node, '-e', "try {require.resolve('sharp')} catch(e) {process.exit(1)}"],
                           cwd=HERE, capture_output=True, text=True, timeout=30)
        sharp = q.returncode == 0
    result = []
    for p in panels:
        owned = [p['code']] + [manifest['helpers'][h]['file'] for h in p['helpers']]
        dependencies = []
        for f in owned:
            body = text.get(f, '')
            if Path(f).suffix == '.py':
                try:
                    for module in python_imports(body):
                        if importlib.util.find_spec(module) is None:
                            dependencies.append('Python:' + module)
                except (SyntaxError, ImportError, ValueError) as error:
                    dependencies.append(str(error))
            if Path(f).suffix == '.R':
                packages = re.findall(r'(?:library|require)\s*\(\s*[\'"]?([A-Za-z][\w.]*)', body)
                packages += re.findall(r'\b([A-Za-z][\w.]*)::', body)
                dependencies += ['R:' + x for x in packages if r['packages'].get(x, 'MISSING') == 'MISSING']
            if Path(f).suffix == '.js' and not sharp:
                dependencies.append('Node.js/sharp')
            if '/System/Library/Fonts/' in body:
                dependencies += ['Arial font: ' + name for name in ['Arial.ttf', 'Arial Bold.ttf', 'Arial Italic.ttf']
                                 if not (Path('/System/Library/Fonts/Supplemental')/name).exists()]
        missing = [x['stage_path'] for x in p['inputs'] if not (project/x['original_path']).is_file()]
        changed = [x['stage_path'] for x in p['inputs'] if (project/x['original_path']).is_file()
                   and sha(project/x['original_path']) != x['sha256']]
        code_errors = {f: syntax.get(f, 'NOT_CHECKED') for f in owned if syntax.get(f) != 'OK'}
        ready = p['status'] in AVAILABLE and not (missing or dependencies or code_errors)
        result.append({'panel': p['panel'], 'source_status': p['status'], 'preflight_ready': ready,
                       'missing_inputs': missing, 'changed_inputs': changed,
                       'missing_dependencies': sorted(set(dependencies)), 'code_errors': code_errors,
                       'execution_status': 'NOT_RUN', 'note': p['note']})
    return {'edition': 2, 'python': sys.executable, 'python_version': sys.version, 'r': r,
            'node': node, 'syntax': syntax, 'panels': result,
            'code_matches_edition_baseline': {f: (HERE/f).is_file() and sha(HERE/f) == digest for f, digest in files.items()},
            'scope': 'Static syntax, file integrity, registered inputs and dependency checks; no plotting execution.'}

def run(manifest, panel, project, rscript, node):
    row = check(manifest, [panel], project, rscript, node)['panels'][0]
    if not row['preflight_ready']:
        print(json.dumps(row, ensure_ascii=True, indent=2))
        return 2
    parent = HERE/'outputs'; parent.mkdir(exist_ok=True)
    stamp = dt.datetime.now(dt.timezone(dt.timedelta(hours=8))).strftime('%Y%m%d_%H%M%S')
    out = Path(tempfile.mkdtemp(prefix=stamp + '_' + panel['panel'] + '_', dir=parent))
    workspace = out/'workspace'; workspace.mkdir()
    for item in panel['inputs']:
        dest = workspace/item['stage_path']; dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(project/item['original_path'], dest)
    script_items = [{'file': panel['code'], 'stage_path': panel['stage_path']}]
    script_items += [manifest['helpers'][h] for h in panel['helpers']]
    for item in script_items:
        dest = workspace/item['stage_path']; dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(HERE/item['file'], dest)
    for directory in panel['directories']:
        (workspace/directory).mkdir(parents=True, exist_ok=True)
    steps = [manifest['helpers'][h] for h in panel['pre_steps']] + [script_items[0]]
    record = {'panel': panel['panel'], 'source_status': panel['status'], 'note': panel['note'],
              'preflight': row, 'steps': [], 'success': False,
              'staged_code': [{'file': x['file'], 'sha256': sha(HERE/x['file'])} for x in script_items]}
    record_path = out/'run_record.json'; write_json(record_path, record)
    for number, item in enumerate(steps, 1):
        suffix = Path(item['file']).suffix.lower()
        program = rscript if suffix == '.r' else node if suffix == '.js' else sys.executable
        args = [program, str(workspace/item['stage_path'])]
        if item['file'] == panel['code']:
            args += panel['args']
        cwd = workspace/panel['cwd']
        log = out/f'{number:02d}_{Path(item["file"]).stem}.log'
        print('Running panel ' + panel['panel'] + ': ' + item['file'], flush=True)
        with log.open('w') as stream:
            q = subprocess.run(args, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT)
        record['steps'].append({'file': item['file'], 'returncode': q.returncode, 'log': log.name})
        write_json(record_path, record)
        if q.returncode:
            print('FAILED: ' + str(log)); return q.returncode
    collected = out/'panel_output'; collected.mkdir()
    errors = []
    for output in panel['outputs']:
        matches = [p for p in workspace.glob(output['pattern']) if p.is_file() and p.stat().st_size]
        if len(matches) != 1:
            errors.append({'pattern': output['pattern'], 'matching_files': len(matches)})
        else:
            shutil.copy2(matches[0], collected/output['name'])
    record.update(success=not errors, output_errors=errors, collected_outputs=[p.name for p in sorted(collected.iterdir())])
    write_json(record_path, record)
    print(('OK: ' if record['success'] else 'OUTPUT CHECK FAILED: ') + str(out))
    return 0 if record['success'] else 3

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--list', action='store_true')
    action.add_argument('--check', nargs='?', const='all', metavar='PANEL')
    action.add_argument('--run', metavar='PANEL')
    parser.add_argument('--project-root', type=Path, default=HERE.parents[1])
    parser.add_argument('--rscript', default='Rscript')
    parser.add_argument('--node', default='node')
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    manifest = json.loads((HERE/'manifest.json').read_text())
    panels = manifest['panels']
    if args.list:
        for p in panels:
            print(f'{p["panel"]:4} {p["code"]:26} {p["status"]:30} {p["title"]}')
        return 0
    selected = [p for p in panels if p['panel'] == (args.run or args.check)] if args.run or args.check != 'all' else panels
    if not selected:
        parser.error('Unknown panel identifier.')
    project = args.project_root.resolve(); rscript = executable(args.rscript); node = executable(args.node)
    if args.run:
        return run(manifest, selected[0], project, rscript, node)
    result = check(manifest, selected, project, rscript, node)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True); write_json(args.report, result)
    for row in result['panels']:
        status = 'READY' if row['preflight_ready'] else 'UNAVAILABLE_SOURCE' if row['source_status'] not in AVAILABLE else 'MISSING_REQUIREMENT'
        print(row['panel'] + ': ' + status)
        for key in ['missing_inputs', 'missing_dependencies', 'code_errors', 'changed_inputs']:
            if row[key]: print('  ' + key + ': ' + json.dumps(row[key], ensure_ascii=True))
    return 0 if all(p['preflight_ready'] for p in result['panels']) else 1

if __name__ == '__main__':
    raise SystemExit(main())
