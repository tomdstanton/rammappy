import ast
from pathlib import Path

import rammappy
import rammappy._rammappy as ext
import rammappy.align as align_mod
import rammappy.dp as dp_mod


def test_stub_exports_and_members_match_runtime():
    stub_path = Path(rammappy.__file__).with_name("_rammappy.pyi")
    tree = ast.parse(stub_path.read_text(encoding="utf-8"))

    stub_classes: dict[str, set[str]] = {}
    stub_functions: set[str] = set()
    stub_constants: set[str] = set()

    for node in tree.body:
        if isinstance(node, ast.ClassDef):
            members: set[str] = set()
            for item in node.body:
                if isinstance(item, ast.FunctionDef):
                    members.add(item.name)
                elif isinstance(item, ast.Assign):
                    for target in item.targets:
                        if isinstance(target, ast.Name):
                            members.add(target.id)
            stub_classes[node.name] = members
        elif isinstance(node, ast.FunctionDef):
            stub_functions.add(node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            stub_constants.add(node.target.id)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    stub_constants.add(target.id)

    # Every constant, function, and class declared in _rammappy.pyi must exist at runtime
    for const_name in stub_constants:
        assert hasattr(ext, const_name), f"Missing runtime constant in _rammappy: {const_name}"

    for fn_name in stub_functions:
        assert hasattr(ext, fn_name), f"Missing runtime function in _rammappy: {fn_name}"

    for cls_name, members in stub_classes.items():
        assert hasattr(ext, cls_name), f"Missing runtime class in _rammappy: {cls_name}"
        runtime_cls = getattr(ext, cls_name)
        for member in members:
            if member in {"__new__", "__buffer__"}:
                continue
            assert hasattr(runtime_cls, member), (
                f"Missing member {cls_name}.{member} on runtime PyClass"
            )

    # Every public runtime symbol in _rammappy must be declared in _rammappy.pyi
    declared = stub_classes.keys() | stub_functions | stub_constants
    for runtime_name in dir(ext):
        if runtime_name.startswith("_"):
            continue
        assert runtime_name in declared, f"Undocumented public symbol on _rammappy: {runtime_name}"

    # Verify __all__ exports on Python modules
    for mod in (rammappy, align_mod, dp_mod):
        for name in mod.__all__:
            assert hasattr(mod, name), f"{mod.__name__}.__all__ lists missing symbol {name}"

    # Verify zero numpy imported anywhere by rammappy
    import sys

    assert "numpy" not in sys.modules
