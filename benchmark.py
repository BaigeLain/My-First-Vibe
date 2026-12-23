"""Run from the repository root. No external packages or downloads."""
import argparse
from statistics import median
from time import perf_counter


def compare(methods, measure):
    samples = {name: [] for name in methods}
    for i in range(3):
        for name in methods[::1 if i % 2 == 0 else -1]:
            samples[name].append(measure(name))
    for name, values in samples.items():
        print(f"{name}  {[round(v, 4) for v in values]} ms  median {median(values):.4f} ms")
    a, b = methods
    print(f"median({b}) / median({a}) = {median(samples[b]) / median(samples[a]):.2f}x")


def goldbach():
    import goldbach_lab as g
    first = None

    def measure(method):
        nonlocal first
        r = g.run(10**7, method)
        if r.failed:
            raise RuntimeError(r.failed)
        if first is None:
            first = r
        else:
            g.verify([first, r])
        return (r.sieve_time + r.elapsed) * 1000

    print("Goldbach 4..10^7, including sieve")
    compare(["位图批量", "逐个枚举"], measure)


def prime_counts():
    import prime_experiment_plus as p
    if not p.CSC.is_file():
        raise SystemExit("素数计时需要 Windows .NET Framework 64 位 C# 编译器。")
    e = p.Engine()
    try:
        e.prepare(p.LMO, 1, 10**14, print)
        for k, expected in [(12, 37607912018), (13, 346065536839), (14, 3204941750802),
                            (15, 29844570422669), (16, 279238341033925)]:
            def measure(method):
                t = perf_counter()
                n = e.count(method, 1, 10**k, 8, print)
                ms = 1000 * (perf_counter() - t)
                if n != expected:
                    raise RuntimeError((method, k, n, expected))
                return ms

            print(f"pi(10^{k}) = {expected}, 8 threads")
            e.shutdown()
            if k <= 14:
                methods = [p.LMO, p.LEH]
                for m in methods:
                    measure(m)
                compare(methods, measure)
            else:
                print(f"LMO fresh process {measure(p.LMO):.3f} ms")
    finally:
        e.cleanup()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="复跑 README 中的计时实验，按 Ctrl+C 中止。")
    parser.add_argument("task", choices=("prime", "goldbach"))
    args = parser.parse_args()
    print("完整基准在部分机器上可能超过 20 秒。按 Ctrl+C 可中止。", flush=True)
    (prime_counts if args.task == "prime" else goldbach)()
