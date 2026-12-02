"""Export the local certificate in Kirschenman's SSSH1 exchange format."""
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = json.loads((HERE/"certificate.json").read_text())
base = (HERE/"base.cert").read_text(encoding="ascii").splitlines()

def rational(x):
    q = Fraction(x)
    return f"{q.numerator}/{q.denominator}"

def value(coefficients, x):
    v = 0
    for c in coefficients:
        v = v*x+c
    return v

def brackets(poly):
    # Each listed interval brackets one simple real root by its endpoint signs.
    intervals = zip(("0.12", "0.52", "1.42", "2.12"), ("0.13", "0.53", "1.43", "2.13"))
    for left,right in intervals:
        a,b = Fraction(left),Fraction(right)
        fa = value(poly,a)
        if fa*value(poly,b) >= 0:
            raise ValueError("root brackets do not match polynomial")
        for i in range(110):
            m = (a+b)/2
            fm = value(poly,m)
            if fm*fa>0:
                a,fa = m,fm
            else:
                b = m
        yield f"{rational(a)} {rational(b)}"

if __name__ == "__main__":
    fields = base[1].split()
    fields[0] = rational(spec["target"])
    base[1] = " ".join(fields)
    n = int(base[2])
    pos = 3
    for _ in range(n):
        pos += 1+int(base[pos].split()[1])
    added = []
    for entry in spec["added"]:
        p = entry["coefficients"]
        added.append(" ".join([rational(entry["weight"]),str(len(p)-1),*map(str,p)]))
        added.extend(brackets(p))
    base[2] = str(n+len(spec["added"]))
    sys.stdout.write("\n".join(base[:pos]+added+base[pos:])+"\n")
