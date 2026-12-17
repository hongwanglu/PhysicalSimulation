#!/usr/bin/env python3
"""用 Decimal 和整数阶乘避免 Ramanujan 级数溢出。"""
from decimal import Decimal, localcontext
from math import factorial


def ramanujan(n=4, precision=60):
    if n < 1 or precision < 16:
        raise ValueError('positive n and precision >= 16 required')
    with localcontext() as ctx:
        ctx.prec = precision
        total = sum((Decimal(factorial(4*k)*(1103+26390*k)) /
                     Decimal(factorial(k)**4 * 396**(4*k)) for k in range(n)), Decimal(0))
        return +(Decimal(9801) / (Decimal(8).sqrt()*total))


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-n', type=int, default=4)
    print(ramanujan(p.parse_args().n))
