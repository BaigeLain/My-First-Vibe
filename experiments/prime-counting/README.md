# 数素数，什么时候直接筛更快？

**只算 π(10¹⁴) 时，Gourdon 用时最短。只查最后 100 万个整数时，直接筛快了 22.6 倍。** 这个实验研究怎样根据查询范围选择算法。输入是包含两端的区间 [L, R]，输出是素数个数，不列出素数，也不检查哥德巴赫分解。

[完整研究报告](PrimeCounting-Research.md) · [计时汇总](lab/final/summary.csv) · [原始记录](lab/final/) · [选择器源码](lab/choose.cpp) · [下载离线包](PrimeCounting-Lab.zip) · [回到仓库首页](../../README.md)

## 为什么宽度会改变胜负？

要知道一段区间里有几个素数，可以直接筛这段，也可以算出两端的累计数量再相减。前者需要筛过的数随区间变宽而增多。后者需要计算两次 π，两个端点相近时，即使区间很窄也要做两次大规模计算。

![直接分段筛与两次 Gourdon 计算在五种区间宽度下的中位耗时](intervals.svg)

固定右端点 R = 10¹⁴。每组预热后测 7 次，计时包含两端计算，不缓存端点答案。

| 区间里有多少个整数 | 两种方法数出的素数个数 | 分段筛 | π(R) − π(L−1)，两次 Gourdon |
| ---: | ---: | ---: | ---: |
| 100 万 | 31,115 | **7.62 ms** | 172.15 ms |
| 1 亿 | 3,100,778 | **36.73 ms** | 165.07 ms |
| 3 亿 | 9,306,047 | **53.40 ms** | 151.29 ms |
| 10 亿 | 31,021,346 | **134.37 ms** | 159.17 ms |
| 30 亿 | 93,065,307 | 379.22 ms | **151.34 ms** |

## 自动选择能省多少时间？

设 W = R − L + 1。在这台机器上试用一条规则，**W ≤ 100√R 时直接筛，更宽时用两次 Gourdon**。[程序](lab/policy.hpp)用整数比较 W² 和 10000R，避免浮点舍入。仅适用于本轮测试的四线程上限和 10¹² ≤ R ≤ 10¹⁴，常数 100 换机器后需要重新验证。

| 怎么测试 | 选中较快方法 | 全用分段筛 | 全用 Gourdon | 按规则选择 |
| --- | ---: | ---: | ---: | ---: |
| [最初的 3 个右端点](lab/final/ranges.csv) | 14/15 | 873.20 ms | 1,088.24 ms | **554.17 ms** |
| [规则确定后，换 3 个新右端点](lab/final/holdout.csv) | 12/12 | 804.32 ms | 611.46 ms | **473.67 ms** |
| [倒序复测，加入 6 个临界区间](lab/final/recheck.csv) | 16/18 | 1,106.13 ms | 939.03 ms | **780.03 ms** |

各列按区间等权，加总每个区间的中位耗时。最后两组有 12 个相同区间，不能合并计算独立命中率。全部 **33 个不同区间**的计数一致。

**一次选错的例子**　R = 9,000,000,000,103，W = 375,000,000。第一轮 Gourdon 稍快。复测时它用了 62.29 ms，分段筛用了 46.20 ms，照规则选择反而慢了 34.8%。两条路径都数出 12,571,573 个素数。分界附近的速度会波动。

## 只算从 1 到 x 的素数个数

单端点计算只调用一次 π。下表是四线程上限下各方法的中位耗时，单位为毫秒。

| x | Meissel | Lehmer | LMO | Deléglise–Rivat | Gourdon |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10¹² | 16.91 | 46.68 | 11.23 | 9.72 | **6.34** |
| 10¹³ | 75.26 | 250.97 | 47.42 | 35.65 | **19.97** |
| 10¹⁴ | 未测 | 未测 | 211.10 | 137.70 | **77.83** |

[单线程与四线程逐次计时](lab/final/prefix.csv) · [LMO 分割参数扫描](lab/final/alpha.csv)

Linux x86-64，AMD EPYC 9V74，GCC 14.2，primecount 9.2，primesieve 13.1。各方法在同一套 C++ 实现中对比。每个输入先预热，再随机打乱执行顺序。五组实验共 967 次正式计时、137 次预热。原仓库的 [Windows 图形程序](../../prime_experiment_plus.py)使用另一套实现，其耗时单独记录。

## 复现实验

### 只核对已有数据

下载仓库，在仓库根目录运行以下命令。需要 Python 3.9 或更高版本，无第三方 Python 依赖。脚本会根据五份原始 CSV 重建汇总表，输出每组的命中次数和耗时。

```bash
cd experiments/prime-counting/lab
python3 analyze.py final
```

### 编译并运行选择器

[下载离线实验包](PrimeCounting-Lab.zip)，**解压到单独的空目录**。包内含上游源码和许可证，无需联网。以下命令从解压目录开始，需要 Linux x86-64、支持 C++20 的 g++、GNU make、Bash、Python 3.9 以上及至少 4 个可用逻辑处理器。

```bash
cd lab
make -j4
./choose 99999999000001 100000000000000
python3 verify.py final
```

示例输出 `31115 sieve`，表示程序用分段筛数出了 31,115 个素数。程序要求 1 ≤ L ≤ R，区间包含两端。以下命令仍在解压后的 lab 目录执行，重新计时，结果写入 rerun 目录。

```bash
bash run.sh
bash ranges.sh
bash holdout.sh
bash alpha.sh
bash recheck.sh
python3 analyze.py
python3 verify.py
```

如需编译仓库中的源码，也可将离线包里的 pc 文件夹解压到本目录，与 lab 并列，再到 lab 内执行相同命令。

### Windows 原程序的分割参数

以下命令从仓库根目录运行，需要 Windows x64、Python、Tk 和 .NET Framework C# 编译器。[参数脚本](lab/windows_scale.py)在临时目录分别构建原版和四个整数乘数版本，保留原脚本。当前发布的数据来自 Linux，未包含这项 Windows 计时。

```powershell
python .\experiments\prime-counting\lab\windows_scale.py .\prime_experiment_plus.py --threads 4 --rounds 7 > windows_results.csv
```

## 代码与许可

本项目提供计时对照、参数扫描、区间选择器和复核脚本。素数计数和筛法来自 [primecount 9.2 及其内置的 primesieve 13.1](https://github.com/kimwalisch/primecount/tree/5721f63eeeff3d8d94a39947ff0a606c695758a5)。离线包保留上游源文件、版权声明与 BSD 2-Clause 许可证，分别见 `pc/COPYING` 和 `pc/lib/primesieve/COPYING`。

离线包 SHA-256 为 `9743cb06d8ea8b5021bbf066b36c25a0af1d74b2608fa6b082d0b70a49ecd7db`。
