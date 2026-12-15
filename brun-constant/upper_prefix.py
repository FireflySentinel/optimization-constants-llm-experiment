"""The known part beyond 4*10^18, less the share already covered by the continuous weight R."""
import io
import lzma
import sys
import zipfile


def prefix(lines):
    C, Y, K = 4 * 10**18, 10**19, 10**23
    total = 1840518 * (K // 10**6)
    stop = count = 0
    for line in lines:
        tag, word, start, width, number = line.split()
        a, h, n = int(start), int(width), int(number)
        b = a + h
        if ((tag, word) != (b"twin_A007508:", b"block") or a != stop
                or h <= 0 or h % 2 or n < 0 or a < C < b):
            raise ValueError("block table")
        stop = b
        count += n
        if b == C and count != 3023463123235320:
            raise ValueError("cumulative count at 4*10^18")
        if a >= C:
            p = a - 1
            den = 7 * p
            num = max(0, 27 * p - 20 * Y)
            # s = num / den lies in [0, 1], and 1 - R = (1-s)^2 (1+2s).
            above = 2 * K * n * (den - num)**2 * (den + 2 * num)
            below = p * den**3
            total += (above + below - 1) // below
    if stop != Y or count != 7237518093734545:
        raise ValueError("end point and cumulative count at 10^19")
    if total >= 1841589 * (K // 10**6):
        raise ArithmeticError("prefix exceeds the stated bound")
    print(total, "× 10^(-23)")
    return total


if __name__ == "__main__":
    source = sys.argv[1] if len(sys.argv) == 2 else io.BytesIO(sys.stdin.buffer.read())
    path = "verification/certificates/chaffin-twin-blocks.txt.xz"
    with zipfile.ZipFile(source) as archive, archive.open(path) as raw:
        with lzma.open(raw, "rb") as table:
            prefix(table)
