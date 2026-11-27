import ast
from pathlib import Path

import rammappy
import rammappy._rammappy as ext


def test_stub_exports_and_members_match_runtime():
    stub_path = Path(rammappy.__file__).with_name("_rammappy.pyi")
    tree = ast.parse(stub_path.read_text(encoding="utf-8"))

    stub_classes: dict[str, set[str]] = {}
    stub_functions: set[str] = set()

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

    # Every function and class declared in _rammappy.pyi must exist at runtime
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
    for runtime_name in dir(ext):
        if runtime_name.startswith("_"):
            continue
        assert runtime_name in stub_classes or runtime_name in stub_functions, (
            f"Undocumented public symbol on _rammappy: {runtime_name}"
        )

    # Verify zero numpy imported anywhere by rammappy
    import sys

    assert "numpy" not in sys.modules
