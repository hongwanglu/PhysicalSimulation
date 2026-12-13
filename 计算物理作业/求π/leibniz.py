#!/usr/bin/env python3
"""Leibniz 交错级数；误差不超过首个舍弃项 4/(2N+1)。"""
import math


def leibniz(n=100000):
    if n < 1:
        raise ValueError('n must be positive')
    return 4 * math.fsum((-1.0 if k % 2 else 1.0) / (2*k+1) for k in range(n))


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-n', type=int, default=100000)
    args = p.parse_args()
    print(f'pi = {leibniz(args.n):.16f}, terms = {args.n}')
