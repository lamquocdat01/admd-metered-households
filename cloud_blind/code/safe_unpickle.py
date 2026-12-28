"""Loads the pickles of the IBM trace without letting them run foreign code.
Step 1 (scan): read the opcodes with pickletools, execute nothing, list every class or function referenced.
Step 2 (load): pickle.Unpickler whose find_class accepts only the names in ALLOW and stops at any other.
  python -I safe_unpickle.py scan <file>
  python -I safe_unpickle.py selftest
"""
import pickle, pickletools, sys, io

ALLOW = {
    ("numpy", "dtype"), ("numpy", "ndarray"),
    ("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct"),
    ("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"),
    ("numpy.core.numeric", "_frombuffer"), ("numpy._core.numeric", "_frombuffer"),
    ("pandas.core.frame", "DataFrame"), ("pandas", "DataFrame"),
    ("pandas.core.internals.managers", "BlockManager"),
    ("pandas._libs.internals", "_unpickle_block"),
    ("pandas.core.indexes.base", "Index"), ("pandas.core.indexes.base", "_new_Index"),
    ("pandas.core.indexes.range", "RangeIndex"),
    ("pandas", "Index"), ("pandas", "RangeIndex"),  # new names in pandas 3, used by selftest only
    ("builtins", "slice"),
}


class Blocked(pickle.UnpicklingError):
    pass


class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) not in ALLOW:
            raise Blocked(f"class not allowed: {module}.{name}")
        return super().find_class(module, name)


def load(path):
    with open(path, "rb") as f:
        return SafeUnpickler(f).load()


def scan(path):
    """Set of (module, name) referenced, read statically. STACK_GLOBAL: inferred from the last two strings, following the memo."""
    found = set(); strs = []; memo = {}; last = None; n = 0
    with open(path, "rb") as f:
        for op, arg, _ in pickletools.genops(f):
            nm = op.name
            if nm == "GLOBAL":
                found.add(tuple(arg.split(" ", 1)))
            elif nm == "STACK_GLOBAL":
                found.add(tuple(strs[-2:]))
            elif nm in ("EXT1", "EXT2", "EXT4", "INST"):
                found.add((nm, str(arg)))
            if nm in ("SHORT_BINUNICODE", "BINUNICODE", "BINUNICODE8", "UNICODE"):
                strs.append(arg); last = arg
            elif nm == "MEMOIZE":
                memo[n] = last; n += 1
            elif nm in ("BINPUT", "LONG_BINPUT", "PUT"):
                memo[int(arg)] = last
            elif nm in ("BINGET", "LONG_BINGET", "GET"):
                v = memo.get(int(arg)); last = v
                if isinstance(v, str):
                    strs.append(v)
            else:
                last = None
            strs = strs[-4:]
    return found


def selftest():
    import os, pandas as pd
    class Evil:
        def __reduce__(self):
            return (os.system, ("echo MUST NOT RUN",))
    try:
        SafeUnpickler(io.BytesIO(pickle.dumps(Evil()))).load(); print("SELFTEST FAIL"); return 1
    except Blocked as e:
        print("blocked as intended:", e)
    pd.set_option("future.infer_string", False)
    d = pd.DataFrame({"n": [1, 2], "l": [[1.0], [2.0, 3.0]]}); r = SafeUnpickler(io.BytesIO(pickle.dumps(d.astype(object)))).load()
    ok = r.shape == (2, 2); print("SELFTEST", "PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        sys.exit(selftest())
    s = scan(sys.argv[2])
    for x in sorted(s):
        print("OK  " if x in ALLOW else "BLOCK", ".".join(x))
