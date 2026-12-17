#!/usr/bin/env python3
"""图片中的 Euler 公式实际是 Basel 平方倒数级数，不是乘积。"""
import math


def euler(n=100000):
    if n < 1:
        raise ValueError('n must be positive')
    return math.sqrt(6 * math.fsum(1.0/(k*k) for k in range(1, n+1)))


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-n', type=int, default=100000)
    args = p.parse_args()
    print(f'pi = {euler(args.n):.16f}, terms = {args.n}')
