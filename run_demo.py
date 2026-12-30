"""Run the single-file IMGT CDR predictor (Python + NumPy only)."""
from pathlib import Path
import numpy as np

EXPR = (Path(__file__).parent / "rules" / "antibody_cdr.py").read_text(encoding="utf-8")
SYM = ".123"  # 0=FR, 1=CDR1, 2=CDR2, 3=CDR3


def predict(seq):
    ns = {"np": np, "x": np.frombuffer(seq.encode("ascii"), dtype=np.uint8)}
    return eval(EXPR, ns)


def format_result(seq, y):
    labels = "".join(SYM[int(v)] for v in y)
    print("seq   :", seq)
    print("region:", labels)
    for k, name in [(1, "CDR1"), (2, "CDR2"), (3, "CDR3")]:
        idx = np.where(y == k)[0]
        if len(idx):
            print(f"  {name}: {seq[idx[0]:idx[-1]+1]}  (pos {idx[0]+1}-{idx[-1]+1}, len {len(idx)})")


if __name__ == "__main__":
    # Trastuzumab (herceptin) heavy chain variable region, IMGT CDR lengths [8,8,13]
    seq = ("EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYA"
           "DSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS")
    format_result(seq, predict(seq))
