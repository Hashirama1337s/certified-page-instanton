#!/usr/bin/env python
"""pkljson.py -- a plain-text (JSON) form of the pickled data files that the certificate programs read.

Why. The lab programs load their stored data with `pickle.load` (the stored Riccati certificates S_*.pkl, the exact
frame data sym.pkl, the blind seat's exact cell operators cells/*.pkl). Loading a pickle can run code, and a pickle
cannot be read by eye. Each of those files is therefore also shipped as JSON, written by this tool, next to it in a
folder `json/`. `tools/replay.py` does not load those shipped pickles by default: it rebuilds each pickle in its work
folder from the JSON file with `decode` below (which can only build numbers, strings, lists, tuples, dicts and
arrays), and the lab programs then load the rebuilt file. (One pickle of the S^2 x S^2 control holds sympy matrices
and has no JSON form; that control is opt-in, see tools/replay.py. Note that sym.json holds formulas as text which
cellop.py evaluates with Python eval: the JSON form is inspectable, not sandboxed.)

The JSON form is exact: integers are JSON integers (any size), floats are written with `repr` (round-trip exact),
complex arrays as lists of [real, imaginary] pairs. Tagged values: {"t": ...} = tuple, {"d": [[key, value], ...]} =
dict, {"nd": dtype, "shape": ..., "data": ...} = numpy array, {"npf": x} = numpy.float64, {"fmpz": "n"} =
flint integer, {"spz": "n"} = sympy Integer. Nothing else occurs in the shipped files; `encode` refuses any other type.

    python tools/pkljson.py export FILE.pkl OUT.json     write the JSON form (and check that it decodes to an equal object)
    python tools/pkljson.py build  IN.json FILE.pkl      rebuild the pickle from JSON
    python tools/pkljson.py check  FILE.pkl IN.json      exit 0 if the JSON decodes to an object equal to the pickle
"""
import json
import pickle
import sys


def encode(o):
    import numpy as np
    t = type(o)
    if o is None or t in (bool, int, str):
        return o
    if t is float:
        return {"f": repr(o)}
    if t is np.float64:
        return {"npf": repr(float(o))}
    if t is list:
        return [encode(v) for v in o]
    if t is tuple:
        return {"t": [encode(v) for v in o]}
    if t is dict:
        return {"d": [[encode(k), encode(v)] for k, v in o.items()]}
    if t is np.ndarray:
        flat = o.reshape(-1)
        if o.dtype == np.complex128:
            data = [[repr(float(z.real)), repr(float(z.imag))] for z in flat]
        elif o.dtype == np.float64:
            data = [repr(float(z)) for z in flat]
        else:
            raise TypeError('array dtype %s' % o.dtype)
        return {"nd": str(o.dtype), "shape": list(o.shape), "data": data}
    name = t.__module__ + '.' + t.__name__
    if name == 'flint.types.fmpz.fmpz':
        return {"fmpz": str(int(o))}
    if name.startswith('sympy.core.numbers.') and getattr(o, 'is_Integer', False):
        return {"spz": str(int(o))}
    raise TypeError('pkljson: unsupported type %s' % name)


def decode(j):
    if j is None or isinstance(j, (bool, int, str)):
        return j
    if isinstance(j, list):
        return [decode(v) for v in j]
    assert isinstance(j, dict) and len(j) in (1, 3), j
    if "f" in j:
        return float(j["f"])
    if "t" in j:
        return tuple(decode(v) for v in j["t"])
    if "d" in j:
        return {decode(k): decode(v) for k, v in j["d"]}
    if "npf" in j:
        import numpy as np
        return np.float64(float(j["npf"]))
    if "nd" in j:
        import numpy as np
        if j["nd"] == 'complex128':
            a = np.array([complex(float(r), float(i)) for r, i in j["data"]], dtype=np.complex128)
        elif j["nd"] == 'float64':
            a = np.array([float(x) for x in j["data"]], dtype=np.float64)
        else:
            raise TypeError(j["nd"])
        return a.reshape(j["shape"])
    if "fmpz" in j:
        from flint import fmpz
        return fmpz(int(j["fmpz"]))
    if "spz" in j:
        import sympy
        return sympy.Integer(int(j["spz"]))
    raise TypeError('pkljson: unknown tag %s' % list(j))


def same(a, b):
    """deep equality with equal types (numpy arrays compared bit for bit)."""
    import numpy as np
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        return list(a.keys()) == list(b.keys()) and all(type(x) is type(y) for x, y in zip(a, b)) and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, np.ndarray):
        return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
    if isinstance(a, float):
        return repr(a) == repr(b)
    return a == b


def load_json(path):
    with open(path, encoding='utf-8') as fh:
        return decode(json.load(fh))


def build(json_path, pkl_path):
    with open(pkl_path, 'wb') as fh:
        pickle.dump(load_json(json_path), fh)


def main(argv):
    if len(argv) != 3 or argv[0] not in ('export', 'build', 'check'):
        sys.exit(__doc__)
    if argv[0] == 'build':
        build(argv[1], argv[2])
        return 0
    with open(argv[1], 'rb') as fh:
        obj = pickle.load(fh)
    if argv[0] == 'export':
        with open(argv[2], 'w', encoding='utf-8', newline='\n') as fh:
            json.dump(encode(obj), fh, separators=(',', ':'))
            fh.write('\n')
    ok = same(obj, load_json(argv[2]))
    print('%s %s: %s' % (argv[0], argv[2], 'equal to the pickle' if ok else 'DIFFERENT'))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
