from short import *
import align, combine
from concurrent.futures import ProcessPoolExecutor


def anchor(f):
    names = {"m": "m2150", "s": "s0150", "g": "g3150", "a": "a0150"}
    return sorted(Path("raw").glob(names[f] + "*"))[1]


align.reference = anchor
align.pix = combine.pix = 0.0315
for f, (ra, de) in points.items():
    align.centers[f] = (f, ra, de, [])
if __name__ == "__main__":
    todo = [
        p for f in sys.argv[1:] for p in sorted(Path("raw").glob(f + "*.npz")) if int(p.name[2:5]) < 250
    ]
    with ProcessPoolExecutor(7) as pool:
        list(pool.map(align.register, todo))
    with ProcessPoolExecutor(4) as pool:
        list(
            pool.map(
                combine.stack, sorted(set(p.name[:5] for p in todo if (Path("grid") / p.name).exists()))
            )
        )
    combine.inventory()
