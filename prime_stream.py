"""流式统计左闭右开区间 [start, end) 中的素数，适用于 Python 3.8+。

直接运行沿用原来的区间。导入后可用 count_primes_in_range(10, 30) 得到 6，
或用 for p in iter_primes(10, 30): print(p) 逐个处理素数。
"""

from math import isqrt
from typing import Iterator, Tuple


START = 1_000_000
END = 12_000_000
BLOCK_SIZE = 1 << 18  # 每段最多容纳 262144 个奇数，标记数组占 256 KiB


def is_prime(n: int) -> bool:
    """单个整数判素。排除 2 和 3 的倍数后，只试除 6k±1。"""
    if n < 2:
        return False
    if n % 2 == 0 or n % 3 == 0:
        return n in (2, 3)
    for d in range(5, isqrt(n) + 1, 6):
        if n % d == 0 or n % (d + 2) == 0:
            return False
    return True


def _odd_primes_up_to(limit: int) -> Tuple[int, ...]:
    """筛出不超过 limit 的奇素数，供每一段重复使用。"""
    # 下标 i 对应奇数 2*i+1。下标 0 对应 1，直接跳过。
    size = (limit + 1) // 2
    flags = bytearray(b"\x01") * size
    for p in range(3, isqrt(limit) + 1, 2):
        if flags[p // 2]:
            first = p * p // 2
            flags[first::p] = b"\x00" * len(range(first, size, p))
    return tuple(2 * i + 1 for i in range(1, size) if flags[i])


def _prime_blocks(
    start: int, end: int, block_size: int
) -> Iterator[Tuple[int, bytearray]]:
    """逐段返回起点和标记数组，标记 i 对应 low + 2*i。"""
    if block_size <= 0:
        raise ValueError("block_size 必须为正整数")
    if start <= 2 < end:
        yield 2, bytearray(b"\x01")  # 单独处理唯一的偶素数

    first_odd = max(start, 3) | 1
    if first_odd >= end:
        return

    primes = _odd_primes_up_to(isqrt(end - 1))
    for low in range(first_odd, end, 2 * block_size):
        high = min(low + 2 * block_size, end)
        size = (high - low + 1) // 2
        flags = bytearray(b"\x01") * size
        for p in primes:
            # 小于 p² 的合数倍已被更小的素数筛过。
            if p * p >= high:
                break
            multiple = max(p * p, ((low + p - 1) // p) * p)
            if multiple % 2 == 0:
                multiple += p
            first = (multiple - low) // 2
            # 相邻奇数倍相差 2p，在数组中相差 p 个位置。
            flags[first::p] = b"\x00" * len(range(first, size, p))
        yield low, flags


def iter_primes(start: int, end: int, block_size: int = BLOCK_SIZE) -> Iterator[int]:
    """按升序逐个产出素数，调用方可随时停止。"""
    for low, flags in _prime_blocks(start, end, block_size):
        for i, flag in enumerate(flags):
            if flag:
                yield low + 2 * i


def count_primes_in_range(start: int, end: int, block_size: int = BLOCK_SIZE) -> int:
    """直接返回素数总数。每段筛完立即计数，无需逐个生成素数。"""
    return sum(flags.count(1) for _, flags in _prime_blocks(start, end, block_size))


if __name__ == "__main__":
    prime_count = count_primes_in_range(START, END)
    print(f"Number of primes between {START} and {END}: {prime_count}")
