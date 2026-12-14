#!/usr/bin/env python3
"""Check an explicit Python script against an independent identity, then run the same bytes."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import types


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digest(data):
    return hashlib.sha256(data).hexdigest()


class Bindings(ast.NodeVisitor):
    """Direct module bindings. Intentionally conservative for comprehensions."""
    def __init__(self, names):
        self.hits = {name: [] for name in names}

    def add(self, name, node):
        if name in self.hits:
            self.hits[name].append(node.lineno)

    def visit_Name(self, node):
        if isinstance(node.ctx, (ast.Store, ast.Del)):
            self.add(node.id, node)

    def visit_FunctionDef(self, node):
        self.add(node.name, node)
        for expr in node.decorator_list + node.args.defaults + node.args.kw_defaults:
            if expr is not None:
                self.visit(expr)

    visit_AsyncFunctionDef = visit_FunctionDef

    def visit_ClassDef(self, node):
        self.add(node.name, node)
        for expr in node.decorator_list + node.bases + node.keywords:
            self.visit(expr)

    def visit_Lambda(self, node):
        # Defaults evaluate at definition in the enclosing scope. The body does not.
        for expr in node.args.defaults + node.args.kw_defaults:
            if expr is not None:
                self.visit(expr)

    def visit_alias(self, node):
        self.add(node.asname or node.name.partition('.')[0], node)

    def visit_ExceptHandler(self, node):
        self.add(node.name, node)
        self.generic_visit(node)

    visit_MatchAs = visit_ExceptHandler
    visit_MatchStar = visit_ExceptHandler

    def visit_MatchMapping(self, node):
        self.add(node.rest, node)
        self.generic_visit(node)


def prepare(args):
    require(sys.flags.isolated and sys.dont_write_bytecode and __debug__,
            'Use an isolated Python interpreter with -IB and assertions enabled')
    require('--' in args, 'Separate the actual script argv with --')
    sep = args.index('--')
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument('--reviewed', nargs=2, action='append', required=True)
    parser.add_argument('--record', action='append', required=True)
    parser.add_argument('--protect', action='append', default=[])
    opt = parser.parse_args(args[:sep])
    require(len(opt.reviewed) == len(opt.record) == 1, 'Duplicate launch identity or record')
    approved, expected = opt.reviewed[0]
    argv = args[sep+1:]
    require(argv and argv[0] == approved, 'Actual entry point differs from reviewed script')
    path = Path(approved)
    require(path.is_absolute() and path.suffix == '.py' and path.is_file()
            and str(path.resolve(strict=True)) == approved, 'Need a canonical absolute Python source path')
    require(re.fullmatch('[0-9a-f]{64}', expected), 'Expected an independent SHA-256')
    data = path.read_bytes()
    require(data and digest(data) == expected, 'Script bytes differ from reviewed digest')
    tree = compile(data, approved, 'exec', flags=ast.PyCF_ONLY_AST, dont_inherit=True)
    bindings = Bindings(opt.protect)
    bindings.visit(tree)
    for name, lines in bindings.hits.items():
        require(name.isidentifier() and len(lines) == 1,
                f'Protected name {name} must have one direct binding, found lines {lines}')
        for statement in ast.walk(tree):
            require(not (isinstance(statement, ast.Global) and name in statement.names),
                    f'Global declaration for protected name {name}')
    code = compile(data, approved, 'exec', dont_inherit=True)
    record = Path(opt.record[0])
    require(record.is_absolute() and str(record.resolve()) == opt.record[0], 'Need a canonical new record path')
    identity = dict(entry=approved, sha256=expected, cwd=os.getcwd(), python=sys.executable,
                    python_version=sys.version, interpreter_sha256=digest(Path(sys.executable).read_bytes()),
                    launcher_sha256=digest(Path(__file__).read_bytes()), protected=bindings.hits,
                    argv_sha256=digest(json.dumps(argv, ensure_ascii=True).encode()),
                    scope='dispatch only, not an exit or result')
    with record.open('x', encoding='utf8') as stream:
        json.dump(identity, stream, indent=2, sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    return code, argv


def dispatch(code, argv):
    target = types.ModuleType('__main__')
    target.__file__ = argv[0]
    target.__cached__ = None
    sys.argv = argv
    sys.modules['__main__'] = target
    exec(code, vars(target))


if __name__ == '__main__':
    try:
        job = prepare(sys.argv[1:])
    except (ValueError, OSError, SyntaxError) as exc:
        raise SystemExit(f'Stopped before dispatch: {exc}')
    dispatch(*job)
