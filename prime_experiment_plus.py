"""离线素数实验室 · Windows 10/11 x64 + Python 3.9 及以上。
直接运行打开界面，或在终端运行 python prime_experiment_plus.py --test。
试除法采用与原文件相同的试除和 Pool 默认分块。流式版仅按批保留结果。
C# 代码随文件提供，调用本机 .NET Framework 编译。无编译器时仅显示 Python 算法。
计时含算法、必要的进程启动与通信，不含首次编译。导出同时保留含准备的时间。
同一次运行可复用基础表，不保存区间答案。需要冷启动时点击“重置计算进程”。
新增 LMO 分段计数，适合宽区间。按最小质因子拆分容斥项，分段处理查询和双素数乘积修正。
该实现使用自写的 C# 分段位图、奇数前缀表与并行归并，完全离线。
"""
import math
import csv
import statistics
import multiprocessing as mp
import os
import atexit
import sys
import queue
import tempfile
import threading
import subprocess
import re
import time
from decimal import Decimal
from pathlib import Path
from bisect import bisect_right
from itertools import compress
from math import isqrt, prod
from typing import Tuple
from functools import lru_cache
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

CPUS = os.cpu_count() or 1
MAX_N = 10**18
BLOCK_SIZE = 1 << 18
DEFAULT_THREADS = 3
WARN_SECONDS = 20
CSC = Path(os.environ.get("SystemRoot", r"C:\Windows")) / "Microsoft.NET/Framework64/v4.0.30319/csc.exe"
LEH, MEI, HYB, SEG, PRE, PLAIN = "Lehmer 计数", "Meissel 计数", "预筛 + MR", "多线程分段筛", "模板预筛", "普通分段筛"
PRUNE, STREAM, ORIGINAL = "剪枝试除 · 6k±1", "流式试除 · 分批", "原始试除 · Pool"
LMO = "LMO 分段计数"
MANAGED = (LMO, LEH, SEG, HYB)
TRIALS = (ORIGINAL,STREAM,PRUNE)
ENGINES = (LMO, LEH, MEI, HYB, SEG, PRE, PLAIN, PRUNE, STREAM, ORIGINAL)

CS = r"""
using System;
using System.Collections.Generic;
using System.Threading;
using System.Threading.Tasks;

// Exact integer boundaries, including prime squares and cubes.
class Counter {
    static int[] primes, small;
    static int[][] phi;
    static int cap, workers;
    static int Root(long n) {
        long r=(long)Math.Sqrt(n);
        while ((r+1)*(r+1)<=n) ++r;
        while (r*r>n) --r;
        return (int)r;
    }
    static int Cube(long n) {
        long r=(long)Math.Pow(n,1.0/3);
        while ((r+1)*(r+1)*(r+1)<=n) ++r;
        while (r*r*r>n) --r;
        return (int)r;
    }
    // Segmented construction avoids allocating an array of sqrt(n) integers.
    static int[] Primes(int limit) {
        var list=new List<int>();
        if(limit>=2) list.Add(2);
        const int block=1<<19;
        bool[] mark=new bool[block];
        for(int low=3;low<=limit;low+=2*block) {
            Array.Clear(mark,0,block);
            int high=Math.Min(limit,low+2*block-2);
            for(int i=1;i<list.Count;i++) {
                int p=list[i];
                if((long)p*p>high) break;
                int first=Math.Max(p*p,(low+p-1)/p*p);
                if((first&1)==0) first+=p;
                for(int k=(first-low)/2;k<=(high-low)/2;k+=p) mark[k]=true;
            }
            for(int n=low;n<=high;n+=2) {
                if(mark[(n-low)/2]) continue;
                list.Add(n);
                if(low==3 && (long)n*n<=high)
                    for(int k=(n*n-low)/2;k<=(high-low)/2;k+=n) mark[k]=true;
            }
        }
        return list.ToArray();
    }
    static int[] wheel;
    static int[] segTable;
    static int segLimit;
    static int[] SieveTable(int limit) {
        if(primes!=null && cap>=limit) return primes;
        if(segTable!=null && segLimit>=limit) return segTable;
        int[] ps=Primes(limit);
        if(limit<=12000000) { segLimit=limit; segTable=ps; }
        return ps;
    }
    static void Setup(long hi) {
        int need=Math.Max(1000,Math.Max(Root(hi),Math.Min(12000000,Cube(hi)*420)));
        if(need<=cap && phi!=null && phi.Length>Math.Min(80,small[Root(Root(hi))])) return;
        cap=need;
        primes=Primes(cap);
        small=new int[cap+1];
        int k=0;
        for(int i=0;i<=cap;i++) {
            if(k<primes.Length && primes[k]==i) k++;
            small[i]=k;
        }
        int rows=Math.Min(80,small[Root(Root(hi))]);
        int width=Math.Min(cap+1,65536);
        phi=new int[rows+1][];
        phi[0]=new int[width];
        for(int i=0;i<width;i++) phi[0][i]=i;
        for(int r=1;r<=rows;r++) {
            int[] prev=phi[r-1], cur=phi[r]=new int[width];
            int p=primes[r-1];
            for(int i=0;i<width;i++) cur[i]=prev[i]-prev[i/p];
        }
        MakeWheel();
    }
    static void MakeWheel() {
        if(wheel==null) {
            wheel=new int[30030];
            for(int i=1;i<30030;i++)
                wheel[i]=wheel[i-1]+((i%2!=0 && i%3!=0 && i%5!=0 &&
                         i%7!=0 && i%11!=0 && i%13!=0)?1:0);
        }
    }
    static long Phi(long x,int k) {
        if(k==0 || x==0) return x;
        if(k<phi.Length && x<phi[0].Length) return phi[k][x];
        if(x<=primes[k-1]) return 1;
        if(x<=cap && (long)primes[k-1]*primes[k-1]>=x) return small[x]-k+1;
        if(k<6) return Phi(x,k-1)-Phi(x/primes[k-1],k-1);
        long sum=(x/30030)*5760+wheel[x%30030];
        for(int i=6;i<k;i++) {
            long w=x/primes[i];
            if(w<phi[0].Length && i<phi.Length) sum-=phi[i][w];
            else if(w<=primes[i-1]) { sum-=k-i; break; }
            else if(w<=cap && (long)primes[i-1]*primes[i-1]>=w) sum-=small[w]-i+1;
            else sum-=Phi(w,i);
        }
        return sum;
    }
    static long Row(long n,int i,int c) {
        long w=n/primes[i], v=w<=cap?small[w]:Pi(w,false);
        if(i<c) {
            int end=small[Root(w)];
            for(int j=i;j<end;j++) {
                long z=w/primes[j];
                v+=(z<=cap?small[z]:Pi(z,false))-j;
            }
        }
        return v;
    }
    static long Pi(long n,bool top) {
        if(n<2) return 0;
        if(n<=cap) return small[n];
        int a=small[Root(Root(n))], b=small[Root(n)], c=small[Cube(n)];
        long sum=(long)(b+a-2)*(b-a+1)/2;
        if(!top || workers==1 || n<100000000) {
            sum+=Phi(n,a);
            for(int i=a;i<b;i++) sum-=Row(n,i,c);
        } else {
            int baseK=Math.Min(a,6);
            sum+=Phi(n,baseK);
            // Stripe the costly rows over all workers. Each owns a local sum.
            int lanes=Math.Min(workers*12,b-baseK);
            Parallel.For(0,lanes,new ParallelOptions{MaxDegreeOfParallelism=workers},lane=>{
                long local=0;
                for(int i=lane+baseK;i<b;i+=lanes)
                    local+=i<a?Phi(n/primes[i],i):Row(n,i,c);
                Interlocked.Add(ref sum,-local);
            });
        }
        return sum;
    }
    // For short intervals at large offsets, first remove small factors.
    // The first 12 prime bases give an exact test over this 64-bit domain.
    // Deterministic base bound: Sorenson & Webster, Strong Pseudoprimes to Twelve Prime Bases.
    static readonly ulong[] bases={2,3,5,7,11,13,17,19,23,29,31,37};
    static ulong High(ulong a,ulong b) {
        ulong al=(uint)a, ah=a>>32, bl=(uint)b, bh=b>>32;
        ulong t=ah*bl+((al*bl)>>32);
        return ah*bh+(t>>32)+((al*bh+(uint)t)>>32);
    }
    static ulong Product(ulong a,ulong b,ulong m,ulong inv) {
        ulong lo=a*b, q=lo*inv;
        ulong r=High(a,b)+High(q,m)+(lo==0?0UL:1UL);
        return r>=m?r-m:r;
    }
    static bool Check(ulong m) {
        if(m<41) return Array.IndexOf(bases,m)>=0;
        ulong d=m-1, inverse=1;
        int s=0;
        while((d&1)==0) {d>>=1;s++;}
        for(int i=0;i<6;i++) inverse*=2-m*inverse;
        inverse=0UL-inverse;
        ulong one=(0UL-m)%m;
        foreach(ulong b in bases) {
            // m <= 10^18, (b >> 1) <= 18: intermediate products fit in ulong.
            ulong x=one, half=(one*(b>>1))%m;
            ulong p=(half+half+(b&1)*one)%m;
            for(ulong e=d;e>0;e>>=1) {
                if((e&1)!=0) x=Product(x,p,m,inverse);
                if(e>1) p=Product(p,p,m,inverse);
            }
            if(x==one || x==m-one) continue;
            bool pass=false;
            for(int r=1;r<s;r++) {
                x=Product(x,x,m,inverse);
                if(x==m-one) { pass=true; break; }
                if(x==one) break;
            }
            if(!pass) return false;
        }
        return true;
    }
    static long Segment(long low,long high,bool hybrid) {
        if(high<2 || high<low) return 0;
        long total=(low<=2?1:0);
        low=Math.Max(3L,low)|1L;
        if(low>high) return total;
        int root=Root(high);
        int[] ps=SieveTable(hybrid?Math.Min(50000,root):root);
        // Large sieve primes seldom strike a small block; use wider blocks there.
        int block=hybrid?8192:(root>10000000?1<<23:1<<19);
        long span=2L*block;
        long blocks=(high-low)/span+1;
        Parallel.For(0L,blocks,new ParallelOptions{MaxDegreeOfParallelism=Math.Min(workers,16)},idx=>{
            long left=low+idx*span;
            int len=(int)Math.Min(block,(high-left)/2+1);
            long right=left+2L*(len-1);
            var composite=new byte[len];
            for(int j=1;j<ps.Length;j++) {
                long p=ps[j];
                if(p>root || (hybrid && p>50000) || p*p>right) break;
                long first=Math.Max(p*p,((left+p-1)/p)*p);
                if((first&1)==0) first+=p;
                for(int k=(int)((first-left)/2);k<len;k+=(int)p) composite[k]=1;
            }
            long count=0;
            if(hybrid) {
                for(int j=0;j<len;j++)
                    if(composite[j]==0 && Check((ulong)(left+2L*j))) count++;
            } else {
                count=len;
                for(int j=0;j<len;j++) count-=composite[j];
            }
            Interlocked.Add(ref total,count);
        });
        return total;
    }
    // Batch evaluation of a combinatorial prime count (LMO decomposition).
    // primes[i] is zero-based. Phi(t,i) removes exactly the first i primes.
    // All arithmetic affecting the answer is integral.
    sealed class BatchCount {
        // Prefix ranks of odd numbers: one 32-bit base per 256 entries.
        // Relative counts within each block are in [0,255].
        sealed class RankTable {
            readonly byte[] offset;
            readonly int[] rank;
            public RankTable(int limit,int[] ps) {
                offset=new byte[(limit+1)>>1];
                rank=new int[(offset.Length+255)>>8];
                int k=1;
                for(int j=0;j<offset.Length;j++) {
                    int odd=(j<<1)+1;
                    if(k<ps.Length && ps[k]==odd) k++;
                    if((j&255)==0) rank[j>>8]=k;
                    offset[j]=(byte)(k-rank[j>>8]);
                }
            }
            public int this[int n] {
                get {
                    if(n<2) return 0;
                    int j=(n-1)>>1;
                    return rank[j>>8]+offset[j];
                }
            }
        }
        static int[] primes;
        static RankTable small;
        static int cap;
        public static void Prepare(long high) {
            int lim=Math.Max(1024,Math.Max(Root(high),(int)Math.Min(1000000L,high)));
            if(cap>=lim) return;
            primes=Primes(lim);
            small=new RankTable(lim,primes);
            cap=lim;
        }
        public static long Evaluate(long n) {
            if(n<2) return 0;
            if(n<=cap) return small[(int)n];
            return new BatchCount(n).Count();
        }
        const int c=6;
        readonly long x;
        readonly int y,a,b,s,h,stride;
        readonly int[] factor, mu;
        readonly ParallelOptions opts;
        public BatchCount(long n) {
            x=n;
            int scale=n<10000000000000L?5:(n<300000000000000L?8:12);
            y=Math.Min(Root(n),Cube(n)*scale);
            a=small[y]; b=small[Root(n)]; s=small[Root(y)];
            h=Math.Max(s,small[Root(Root(n))]);
            stride=h+1;
            opts=new ParallelOptions{MaxDegreeOfParallelism=workers};
            factor=new int[y+1]; mu=new int[y+1];
            for(int i=1;i<=y;i++) {factor[i]=y+1;mu[i]=1;}
            for(int i=a-1;i>=0;i--) {
                int p=primes[i];
                for(int m=p;m<=y;m+=p) {factor[m]=p;mu[m]=-mu[m];}
                if(p<=y/p) for(int m=p*p;m<=y;m+=p*p) mu[m]=0;
            }
        }
        // In a branch of inclusion-exclusion whose product has just passed y,
        // if p > sqrt(y), its previous product must be a single larger prime.
        // When t < p*p, Phi(t,i) has only 1 and surviving primes.
        long Easy(int i) {
            long p=primes[i], w=x/p;
            int first=Math.Max(i+1,small[(int)Math.Min(y,w/(p*p))]);
            if(first>=a) return 0;
            int end=small[(int)Math.Min(y,w/p)];
            if(end<=first) return a-first;
            long result=a-end;
            int j=end-1;
            while(j>=first) {
                int t=(int)(w/primes[j]), k=small[t];
                if(k<=j && k<primes.Length) {
                    // Use one lookup for every q such that pi(w/q) = k.
                    int from=Math.Max(first,small[(int)Math.Min(y,w/primes[k])]);
                    result+=(long)(k-i+1)*(j-from+1);
                    j=from-1;
                } else {
                    result+=k-i+1;
                    j--;
                }
            }
            return result;
        }
        // Each segment stores only odd numbers, with bit zero representing L+1.
        // 1 stays set, compensating for the absence of the prime 2.
        sealed class Bits {
            readonly ulong[] words;
            int cursor, count;
            public Bits(int span) {
                words=new ulong[span>>7];
                for(int j=0;j<words.Length;j++) words[j]=ulong.MaxValue;
            }
            static int Pop(ulong v) {
                v-=((v>>1)&0x5555555555555555UL);
                v=(v&0x3333333333333333UL)+((v>>2)&0x3333333333333333UL);
                return (int)((((v+(v>>4))&0x0F0F0F0F0F0F0F0FUL)*0x0101010101010101UL)>>56);
            }
            public void Reset() {cursor=0;count=0;}
            public int Prefix(int odds) {
                int block=odds>>6, rest=odds&63;
                for(;cursor<block;cursor++) count+=Pop(words[cursor]);
                return rest==0?count:count+Pop(words[block]&((1UL<<rest)-1));
            }
            public void Strike(long left,int p) {
                long first=Math.Max((long)p*p,(left+p-1)/p*p);
                if((first&1)==0) first+=p;
                int stop=words.Length<<6;
                for(int j=(int)((first-left)>>1);j<stop;j+=p)
                    words[j>>6]&=~(1UL<<(j&63));
            }
        }
        // For each sieve depth i a segment records the coefficient of the
        // unknown prefix and its own survivor count. A small final scan adds
        // the earlier segments' contributions, so segments run independently.
        long Part(int index,int off,int span,int[] counts,int[] weights) {
            long left=(long)index*span, right=left+span;
            var bits=new Bits(span);
            long value=0;
            int upto=small[Root(right-1)];
            int need=left==0?h:Math.Min(h,small[Root(x/left)]);
            for(int i=1;i<Math.Max(upto,need);i++) {
                int p=primes[i];
                if(i>=c && i<need) {
                    bits.Reset();
                    long w=x/p;
                    int lo=(int)Math.Max(y/p,Math.Min(y,w/right));
                    int hi=left==0?y:(int)Math.Min(y,w/left);
                    int coefficient=0;
                    if(i<s) {
                        for(int m=hi-((hi+1)&1);m>lo;m-=2) {
                            if(factor[m]<=p || mu[m]==0) continue;
                            int r=bits.Prefix((int)((w/m-left+1)>>1));
                            value-=(long)mu[m]*(r-i+1);
                            coefficient-=mu[m];
                        }
                    } else {
                        hi=(int)Math.Min(hi,w/((long)p*p));
                        int start=Math.Max(i+1,small[lo]);
                        for(int j=small[hi]-1;j>=start;j--) {
                            int r=bits.Prefix((int)((w/primes[j]-left+1)>>1));
                            value+=r-i+1;
                            coefficient++;
                        }
                    }
                    counts[off+i]=bits.Prefix(span>>1);
                    weights[off+i]=coefficient;
                }
                if(i<upto) bits.Strike(left,p);
            }
            // P2: subtract products of two primes greater than y.
            bits.Reset();
            int first=Math.Max(a,small[(int)Math.Min(Root(x),x/right)]);
            int end=left==0?b:small[(int)Math.Min(Root(x),x/left)];
            for(int j=end-1;j>=first;j--) {
                value+=j-bits.Prefix((int)((x/primes[j]-left+1)>>1));
                weights[off+h]--;
            }
            counts[off+h]=bits.Prefix(span>>1);
            return value;
        }
        public long Count() {
            long total=a-1;
            for(int m=1;m<=y;m+=2) {
                if(mu[m]==0 || factor[m]<=primes[c-1]) continue;
                long q=x/m;
                total+=mu[m]*(q/30030*5760+wheel[q%30030]);
            }
            int lanes=workers*8;
            Parallel.For(0,lanes,opts,lane=>{
                long local=0;
                for(int i=Math.Max(s,c)+lane;i<a;i+=lanes) local+=Easy(i);
                Interlocked.Add(ref total,local);
            });
            long z=x/y;
            int span=1<<19;
            while(span>4096 && z<(long)span*workers*2) span>>=1;
            int parts=(int)(z/span)+1;
            long[] prefix=new long[stride];
            // Only retain 512 pieces of the prefix scan at a time.
            int batch=Math.Min(512,parts);
            int[] counts=new int[batch*stride], weights=new int[batch*stride];
            for(int from=0;from<parts;from+=batch) {
                int num=Math.Min(batch,parts-from);
                if(from>0) {
                    Array.Clear(counts,0,counts.Length);
                    Array.Clear(weights,0,weights.Length);
                }
                Parallel.For(0,num,opts,k=>{
                    long local=Part(from+k,k*stride,span,counts,weights);
                    Interlocked.Add(ref total,local);
                });
                for(int k=0;k<num;k++) {
                    int off=k*stride;
                    for(int i=c;i<=h;i++) {
                        total+=prefix[i]*weights[off+i];
                        prefix[i]+=counts[off+i];
                    }
                }
            }
            return total;
        }
    }

    // Input: mode, inclusive lower / upper bounds and thread limit.
    static void Main() {
        string line;
        while((line=Console.ReadLine())!=null) {
            string[] args=line.Split(' ');
            long l=long.Parse(args[1]),h=long.Parse(args[2]);
            workers=int.Parse(args[3]);
            if(args[0]=="batch") {
                MakeWheel();
                BatchCount.Prepare(h);
                Console.WriteLine(BatchCount.Evaluate(h)-BatchCount.Evaluate(l-1));
            } else if(args[0]=="lehmer") {
                Setup(h);
                Console.WriteLine(Pi(h,true)-Pi(l-1,true));
            } else Console.WriteLine(Segment(l,h,args[0]=="hybrid"));
            Console.Out.Flush();
        }
    }
}"""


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


def count_presieved(start: int, end: int, template_on=True) -> int:
    """先制作小素数筛选模板，再用模板初始化每一段。"""
    if start >= end or end <= 2:
        return 0
    primes = _odd_primes_up_to(isqrt(end - 1))
    small = primes[:5] if template_on else ()  # 3、5、7、11、13（如果存在）
    period = prod(small)
    total = int(start <= 2 < end) + sum(start <= p < end for p in small)
    low = max(start, 3) | 1
    pattern = bytearray(b"\x01") * period
    for p in small:
        # 求出第一个满足 (low + 2*i) % p == 0 的下标 i。
        first = (-low * ((p + 1) // 2)) % p
        pattern[first::p] = bytearray(period // p)

    # 让每段的长度都是周期的整数倍，这样下一段也能直接复用模板。
    size = (1 << 19) // period * period
    template = pattern * (size // period)
    squares = [(p, p * p) for p in primes[len(small):]]
    for base in range(low, end, 2 * size):
        n = min(size, (end - base + 1) // 2)
        flags = template[:n]
        for p, square in squares:
            if square >= base + 2 * n:
                break
            first = (square - base) // 2
            if first < 0:
                first %= p
            if first < n:
                flags[first::p] = bytearray((n - 1 - first) // p + 1)
        total += flags.count(1)
    return total


WHEEL = [0]
for _i in range(1, 211):
    WHEEL.append(WHEEL[-1] + int(all(_i % p for p in (2, 3, 5, 7))))


@lru_cache(maxsize=1)
def _meissel_primes(limit):
    flags = bytearray(b"\x01") * ((limit + 1) // 2)
    flags[0] = 0
    for p in range(3, isqrt(limit) + 1, 2):
        if flags[p // 2]:
            first = p * p // 2
            flags[first::p] = bytearray(len(range(first, len(flags), p)))
    primes = [2]
    primes.extend(compress(range(1, limit + 1, 2), flags))
    return primes


def count_meissel(start: int, end: int) -> int:
    """计算 [start, end) 中的素数总数。适合上界适中且较宽的区间。"""
    if end <= 2 or start >= end:
        return 0
    # y 为向上取整的立方根。大于 y 的三个数相乘一定超过上界。
    top = end - 1
    y = int(top ** (1 / 3))
    while y ** 3 < top:
        y += 1
    while (y - 1) ** 3 >= top:
        y -= 1

    if y > 5000:
        raise ValueError("超出内置 Meissel 范围")
    # 只需筛到 top/y，足以查询后面所有素数对的第二个因子。
    limit = max(343, y, top // y)
    primes = _meissel_primes(limit)
    cut = bisect_right(primes, y)

    prefix = WHEEL

    def phi(x: int, k: int) -> int:
        """1 到 x 中，不能被前 k 个素数整除的整数个数。"""
        if k == 4:
            return (x // 210) * 48 + prefix[x % 210]
        p = primes[k - 1]
        if x <= p:
            return 1
        if x <= limit and x < p * p:
            return bisect_right(primes, x) - k + 1
        return phi(x, k - 1) - phi(x // p, k - 1)

    def pi(n: int) -> int:
        if n <= limit:
            return bisect_right(primes, n)
        # 筛掉小素数的倍数后，剩下 1、大素数和两个大素数的乘积。
        result = phi(n, cut) + cut - 1
        for j in range(cut, bisect_right(primes, isqrt(n))):
            result -= bisect_right(primes, n // primes[j]) - j
        return result

    return pi(top) - pi(start - 1)



def number(text):
    s = text.strip().replace("，", ",")
    if len(s) > 64:
        raise ValueError("数字太长。")
    if "," in s and not re.fullmatch(r"\d{1,3}(,\d{3})+", s):
        raise ValueError("请检查千位分隔符。")
    s = s.replace(",", "")
    power = re.fullmatch(r"10\s*(?:\^|\*\*)\s*(\d{1,2})", s)
    if power:
        s = "1e" + power[1]
    if not re.fullmatch(r"\d+(?:\.\d+)?(?:[eE]\+?\d{1,2})?", s):
        raise ValueError("请输入非负整数，也支持 10^12、1e12 和 1,000,000。")
    n = Decimal(s)
    if n != n.to_integral_value() or n > MAX_N + 1:
        raise ValueError("请输入 0 到 10^18 之间的整数。")
    return int(n)


def bounds(start, end, inclusive):
    lo, hi = number(start), number(end) - int(not inclusive)
    if hi < lo:
        raise ValueError("区间为空。若只测试一个数，请勾选“包含终点”。")
    if hi > MAX_N:
        raise ValueError("本程序的最大上界为 10^18。")
    return lo, hi


def original_is_prime(n):
    """原始逐个试除，保留原文件的浮点平方根和试除顺序。"""
    if n <= 1:
        return False
    for i in range(2, int(math.sqrt(n)) + 1):
        if n % i == 0:
            return False
    return True


def pruned_is_prime(n):
    if n <= 1:
        return False
    if n % 2 == 0 or n % 3 == 0:
        return n in (2, 3)
    for d in range(5, isqrt(n) + 1, 6):
        if n % d == 0 or n % (d + 2) == 0:
            return False
    return True


def pool_count(method, lo, hi, workers, stop):
    """复用原版的整张布尔列表和默认分块。异步等待允许用户中止。"""
    if stop.is_set():
        raise Cancelled()
    fn = original_is_prime if method in (ORIGINAL,STREAM) else pruned_is_prime
    pool = mp.get_context("spawn").Pool(workers)
    try:
        # Pool.map 内部也调用异步映射。这里分次等待，方便中途终止进程池。
        step=262144 if method==STREAM else hi-lo+1
        total=0
        for start in range(lo,hi+1,step):
            if stop.is_set():
                raise Cancelled()
            task=pool.map_async(fn, range(start, min(hi+1,start+step)))
            while not task.ready():
                if stop.is_set():
                    raise Cancelled()
                task.wait(0.04)
            if stop.is_set():
                raise Cancelled()
            total+=sum(task.get())
            del task
        return total
    finally:
        pool.terminate()
        pool.join()


def available_ram():
    if os.name == "nt":
        import ctypes
        class Memory(ctypes.Structure):
            _fields_ = [("length",ctypes.c_uint32),("load",ctypes.c_uint32),
                        ("total",ctypes.c_uint64),("free",ctypes.c_uint64),
                        ("remaining",ctypes.c_uint64*5)]
        info=Memory()
        info.length=ctypes.sizeof(info)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(info)):
            return info.free
    return None


def issue(method, lo, hi, w):
    width = hi-lo+1
    if method in (ORIGINAL,PRUNE):
        # 输出列表、序列化分块与子进程会同时占用内存。
        ram=available_ram()
        required=width*24 + w*32*1024**2
        if (ram and required>ram*0.55) or (not ram and width>60000000):
            return ("整表试除的内存需求过高，请缩小区间。"
                    f"仅结果列表就约需 {width*8/1024**3:,.2f} GiB。")
    if method in MANAGED and not CSC.is_file():
        return "本机缺少 Windows 自带的 C# 编译器，请选 Python 算法。"
    if method == MEI and hi>5000**3:
        return "Meissel 本版上界为 1250 亿。"
    if method in (PRE, PLAIN) and (hi>10**14 or width>10**9):
        return "Python 分段筛上界为 10^14，区间长度上限为 10 亿。"
    if method == HYB and width>50000000:
        return "预筛 + MR 适合窄区间，长度上限为 5000 万。"
    if method == LMO and hi>10**16:
        return "LMO 本版上界为 10^16。更高起点的小区间可选预筛 + MR。"
    if method == LEH and hi>10**15:
        return "内置 Lehmer 的上界为 10^15。"
    if method == SEG and width>10**10:
        return "多线程分段筛的区间长度上限为 100 亿。"
    return ""


def estimate(method, lo, hi, limit, ready, warm):
    """秒。使用本机样本拟合量级，另计一次性准备成本，不参与真实计时。"""
    width=hi-lo+1
    threads=effective_workers(method,lo,hi,limit)
    setup=(0 if ready else 0.45)+(0 if warm else 0.09)
    if method in TRIALS:
        # 素数密度约为 1/log(x)，试除成本主要来自素数的 sqrt(x) 次取模。
        x=max(10,(lo+hi)/2)
        scale=math.sqrt(x/6500000)*math.log(6500000)/math.log(x)
        speed=min(threads,7)**0.76
        cost=76*width/11000000*(0.07+0.93*scale)/speed
        if width<threads*16:
            cost=max(cost, math.sqrt(max(hi,1))*5e-8)
        return 0.23+0.043*threads+cost*(0.44 if method==PRUNE else 1)
    if method in (PLAIN,PRE):
        blocks=(width+999999)//1000000
        return (0.00019 + width*(1.42e-9 if method==PLAIN else 1.1e-9)
                + (0.032+0.014*blocks)*math.sqrt(hi/1e12)
                + (0.1 if width>20000000 or hi>10**12 else 0))
    if method==MEI:
        return 0.00018+0.045*((hi/1e9)**0.84+(lo/1e9)**0.84)+(0.1 if hi>1e9 else 0)
    if method==LMO:
        # 保守估时，包含两端的计数成本。此处不用于选择或替换算法。
        return setup+0.002+0.018*((hi/1e12)**0.66+(lo/1e12)**0.66)*(8/threads)**0.80
    if method==LEH:
        return setup+0.0004+0.044*((hi/1e12)**0.84+(lo/1e12)**0.84)*(8/threads)**0.84
    if method==HYB:
        return setup+0.001+width*2.9e-8*(8/threads)**0.85
    root=math.sqrt(hi)
    span=2**24 if isqrt(hi)>10000000 else 2**20
    blocks=(width+span-1)//span
    return setup+0.001+root*2.3e-9+(width*2.1e-9+root*blocks*5.5e-10)/threads**0.82


def approx(sec):
    if sec<0.001:
        return "不到 1 毫秒"
    if sec<1:
        return f"{sec*1000:.0f} 毫秒"
    if sec<60:
        return f"{sec:.1f} 秒"
    if sec<3600:
        return f"{sec/60:.1f} 分钟"
    if sec<86400:
        return f"{sec/3600:.1f} 小时"
    return f"{sec/86400:,.1f} 天"


class Cancelled(Exception):
    pass


class Engine:
    def __init__(self):
        self.temp = tempfile.TemporaryDirectory(prefix="prime_lab_")
        self.exe = Path(self.temp.name) / "Counter.exe"
        self.proc = None
        atexit.register(self.shutdown)
        self.ready = False
        self.stop = threading.Event()

    def run(self, args):
        if self.stop.is_set():
            raise Cancelled()
        with subprocess.Popen([str(x) for x in args], stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, stdin=subprocess.DEVNULL,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)) as child:
            while True:
                try:
                    out, err = child.communicate(timeout=0.1)
                    break
                except subprocess.TimeoutExpired:
                    if self.stop.is_set():
                        child.kill()
                        child.communicate()
                        raise Cancelled()
            if self.stop.is_set():
                raise Cancelled()
            if child.returncode:
                detail = (err or out).decode("utf-8", "replace")[-320:]
                raise RuntimeError("计算进程异常退出。请检查可用内存或更换算法。\n" + detail)
            return out.decode("utf-8", "replace").strip()

    def shutdown(self):
        proc, self.proc = self.proc, None
        if proc is None:
            return
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        proc.stdin.close()
        proc.stdout.close()

    def request(self, method, lo, hi, workers):
        """复用一个串行请求通道。引擎内部并行，不保存区间计数结果。"""
        if self.stop.is_set():
            raise Cancelled()
        if self.proc is None or self.proc.poll() is not None:
            self.shutdown()
            proc = self.proc = subprocess.Popen(
                [str(self.exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL, text=True, encoding="ascii",
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            responses = self.responses = queue.Queue()

            def read_lines():
                try:
                    for line in proc.stdout:
                        responses.put(line.strip())
                finally:
                    responses.put(None)
            threading.Thread(target=read_lines, daemon=True).start()

        mode = {LMO: "batch", SEG: "seg", LEH: "lehmer", HYB: "hybrid"}[method]
        try:
            self.proc.stdin.write(f"{mode} {lo} {hi} {workers}\n")
            self.proc.stdin.flush()
            while not self.stop.is_set():
                try:
                    line = self.responses.get(timeout=0.05)
                except queue.Empty:
                    continue
                if line is None or not line.isdecimal():
                    raise RuntimeError("后台计算异常退出，请检查可用内存后重试。")
                return int(line)
            raise Cancelled()
        except Exception:
            self.shutdown()
            raise

    def prepare(self, method, lo, hi, status):
        if self.stop.is_set():
            raise Cancelled()
        if method in MANAGED and not self.ready:
            if not CSC.is_file():
                raise ValueError("未找到本机编译器，请使用 Python 算法。")
            status("正在准备 Windows 多线程引擎，首次编译不计入耗时…")
            source = self.exe.with_suffix(".cs")
            source.write_text(CS, encoding="ascii")
            self.run([CSC, "/nologo", "/optimize+", "/platform:x64", "/out:" + str(self.exe), source])
            self.ready = True

    def count(self, method, lo, hi, workers, status):
        if hi < 2:
            return 0
        if method in TRIALS:
            return pool_count(method,lo,hi,workers,self.stop)
        if method in MANAGED:
            return self.request(method,lo,hi,workers)
        if (method == MEI and hi > 10**9) or (method in (PRE,PLAIN) and (hi-lo > 20000000 or hi > 10**12)):
            return int(self.run([sys.executable,Path(__file__).resolve(),"--worker",
                                 {PRE:"pre",PLAIN:"plain",MEI:"mei"}[method],lo,hi]))
        if method == MEI:
            return count_meissel(lo,hi+1)
        return count_presieved(lo,hi+1,method==PRE)

    def cleanup(self):
        self.shutdown()
        atexit.unregister(self.shutdown)
        self.temp.cleanup()


def effective_workers(method, lo, hi, workers):
    if method in (PRE, PLAIN, MEI) or (method == LEH and hi < 10**8) or (method == LMO and hi <= 10**6):
        return 1
    if method in (SEG, HYB):
        span = 2**14 if method == HYB else (2**24 if hi >= 10000001**2 else 2**20)
        return max(1, min(16, workers, (hi-lo+span)//span))
    return workers


def elapsed_str(t):
    return f"{t*1000:,.3f} 毫秒" if t < 1 else f"{t:,.3f} 秒"


NAVY, BLUE, MUTED, LINE, PAPER = "#142E46", "#10685D", "#496278", "#D8E2E7", "#F1F5F7"
FONT = "Microsoft YaHei UI"


class App:
    def __init__(self, root):
        self.root = root
        self.engine = Engine()
        self.events = queue.Queue()
        self.busy = self.closing = False
        self.latest = None
        self.history = []
        self.settings = []
        root.title("离线素数实验室  ·  Prime Lab")
        root.configure(bg=PAPER)
        root.minsize(780, 630)
        root.protocol("WM_DELETE_WINDOW", self.close)
        root.bind("<Return>", lambda e: self.start() if not self.busy else None)
        root.bind("<Escape>", lambda e: self.cancel())
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(".", font=(FONT, 10))
        style.configure("TButton", background="white", foreground=NAVY, padding=(10, 6),
                        bordercolor=LINE, lightcolor="white", darkcolor="white")
        style.map("TButton", background=[("active", "#DFECEC")], foreground=[("disabled", "#83939C")])
        style.configure("Main.TButton", background=BLUE, foreground="white",
                        bordercolor=BLUE, lightcolor=BLUE, darkcolor=BLUE,
                        font=(FONT, 11, "bold"), padding=(22, 7))
        style.map("Main.TButton", background=[("disabled", "#89ACA7"), ("active", "#0C544B")],
                  foreground=[("disabled", "white")])
        style.configure("TCheckbutton", background="white", foreground=MUTED)
        style.map("TCheckbutton", background=[("active", "white")])
        style.configure("TEntry", fieldbackground="#FAFCFD", bordercolor=LINE, padding=6)
        style.configure("TCombobox", padding=5, bordercolor=LINE)
        style.map("TCombobox", fieldbackground=[("readonly", "#FAFCFD")])
        style.configure("Treeview", rowheight=30, background="white", fieldbackground="white",
                        borderwidth=0, foreground=NAVY, font=(FONT, 10))
        style.configure("Treeview.Heading", background="#E2EBEE", foreground=MUTED,
                        font=(FONT, 9, "bold"), padding=5)
        style.map("Treeview", background=[("selected", "#D1EDE5")], foreground=[("selected", NAVY)])
        head = tk.Frame(root, bg=NAVY, padx=24, pady=12)
        head.pack(fill="x")
        self.label(head, "素数实验室", 16, "white", True).pack(side="left")
        self.label(head, "   /   PRIME LAB +", 10, "#9EDBD1", True).pack(side="left")
        self.button(head,"导出实验记录",self.export).pack(side="right")
        self.button(head,"重置计算进程",self.reset_engine).pack(side="right",padx=7)
        self.label(head, f"本地运行   ·   {CPUS} 个逻辑处理器", 9, "#C3D9E3").pack(side="right",padx=14)
        form = tk.Frame(root, bg="white", padx=22, pady=14)
        form.pack(fill="x", padx=20, pady=(16, 10))
        presets = tk.Frame(form, bg="white")
        presets.pack(fill="x")
        self.label(presets, "快速选择", 10, MUTED, True).pack(side="left", padx=(0, 12))
        for name, left, right, inc in [
            ("原始区间", "1,000,000", "12,000,000", False),
            ("1 到 10¹²", "1", "10^12", True),
            ("1 到 10¹⁵", "1", "10^15", True),
            ("1 到 10¹⁶", "1", "10^16", True),
            ("10¹⁸ 前 100 万", "999,999,999,999,000,001", "10^18", True)]:
            self.button(presets, name, lambda a=left,b=right,c=inc:self.preset(a,b,c)).pack(side="left",padx=3)
        grid = tk.Frame(form, bg="white")
        grid.pack(fill="x", pady=(12,6))
        self.a, self.b = tk.StringVar(value="1,000,000"), tk.StringVar(value="12,000,000")
        self.inc = tk.BooleanVar(value=False)
        self.mode = tk.StringVar(value=LMO if CSC.is_file() else MEI)
        self.threads = tk.StringVar(value=str(DEFAULT_THREADS))
        for col, title in enumerate(("起点（包含）", "终点", "算法（上快下慢）", "并行数")):
            grid.columnconfigure(col, weight=1 if col < 2 else 0)
            self.label(grid,title,10,MUTED,True).grid(row=0,column=col,sticky="w",pady=(0,5))
        self.check=ttk.Checkbutton(grid,text="包含终点",variable=self.inc)
        self.check.grid(row=0,column=1,sticky="e",padx=(0,14),pady=(0,5))
        for col,var in enumerate((self.a,self.b)):
            w=ttk.Entry(grid,textvariable=var,width=24,font=("Consolas",11))
            w.grid(row=1,column=col,sticky="ew",padx=(0,12))
            self.settings.append(w)
        self.combo=ttk.Combobox(grid,textvariable=self.mode,values=ENGINES,state="readonly",width=18)
        self.combo.grid(row=1,column=2,sticky="ew",padx=(0,12))
        self.pool=ttk.Combobox(grid,textvariable=self.threads,values=list(range(1,max(3,CPUS)+1)),width=6,state="readonly")
        self.pool.grid(row=1,column=3,sticky="ew")
        self.preview = self.label(form, "", 9, MUTED)
        self.preview.pack(anchor="w")
        bar=tk.Frame(form,bg="white")
        bar.pack(fill="x",pady=(12,0))
        self.go=self.button(bar,"开始计算   ↵",self.start,True)
        self.go.pack(side="left")
        style.configure("Stop.TButton",font=(FONT,11,"bold"),padding=(18,7),
                        background="#B63628",foreground="white",bordercolor="#B63628",lightcolor="#B63628",darkcolor="#B63628")
        style.map("Stop.TButton",background=[("disabled","#EAD8D4"),("active","#952E23")],
                  foreground=[("disabled","#875650")])
        self.abort=ttk.Button(bar,text="停止计算   Esc",command=self.cancel,style="Stop.TButton")
        self.abort.pack(side="left",padx=8)
        self.abort.state(["disabled"])
        self.label(bar,"按预计耗时排序，原始方案固定在最下方",9,MUTED).pack(side="right")
        result=tk.Frame(root,bg="#DDF1EC",padx=20,pady=12)
        result.pack(fill="x",padx=20)
        self.label(result,"区间内的素数个数",10,BLUE,True).grid(row=0,column=0,sticky="w")
        result.columnconfigure(0,weight=1)
        self.value=self.label(result,"—",25,NAVY,True)
        self.value.grid(row=1,column=0,sticky="w")
        self.copybtn=self.button(result,"复制结果",self.copy)
        self.copybtn.grid(row=1,column=1,sticky="e")
        self.copybtn.state(["disabled"])
        self.status=self.label(result,"选择区间后按回车开始。",10,BLUE)
        self.status.config(wraplength=700,justify="left")
        self.status.grid(row=2,column=0,columnspan=2,sticky="w")
        self.timer=self.label(result,"",10,MUTED,True)
        self.timer.grid(row=0,column=1,sticky="e")
        line=tk.Frame(root,bg=PAPER)
        line.pack(fill="x",padx=22,pady=(12,6))
        self.label(line,"最近计算",11,NAVY,True).pack(side="left")
        self.label(line,"双击记录填回参数  ·  同区间自动比较耗时",9,MUTED).pack(side="right")
        panel=tk.Frame(root,bg="white")
        panel.pack(fill="both",expand=True,padx=20,pady=(0,16))
        self.table=ttk.Treeview(panel,columns=("range","count","method","cpu","time"),show="headings",height=4)
        for key,name,width,anchor in [("range","实际区间（含两端）",265,"w"),("count","素数个数",155,"e"),
              ("method","方法",148,"center"),("cpu","并行数",62,"center"),("time","耗时",117,"e")]:
            self.table.heading(key,text=name,anchor=anchor)
            self.table.column(key,width=width,minwidth=60,anchor=anchor)
        scroll=ttk.Scrollbar(panel,command=self.table.yview)
        scroll.pack(side="right",fill="y")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.pack(fill="both",expand=True)
        self.table.bind("<Double-1>",self.restore)
        for v in (self.a,self.b,self.inc,self.mode,self.threads):
            v.trace_add("write",self.update_preview)
        self.update_preview()
        root.after(60,self.poll)

    def label(self,parent,text,size,color,bold=False):
        return tk.Label(parent,text=text,bg=parent["bg"],fg=color,
                        font=(FONT,size,"bold" if bold else "normal"),anchor="w")

    def button(self,parent,text,fn,main=False):
        w=ttk.Button(parent,text=text,command=fn,style="Main.TButton" if main else "TButton")
        self.settings.append(w)
        return w

    def preset(self,a,b,inc):
        self.a.set(a)
        self.b.set(b)
        self.inc.set(inc)

    def route(self):
        lo,hi=bounds(self.a.get(),self.b.get(),self.inc.get())
        return lo,hi,self.mode.get(),int(self.threads.get())

    def prediction(self,m,lo,hi,w):
        warm=self.engine.proc is not None and self.engine.proc.poll() is None
        estimate_s=estimate(m,lo,hi,w,self.engine.ready,warm)
        actual=[r[5] for r in self.history if r[:4]==(lo,hi,m,w)]
        if actual:
            # 已经测过的条件优先使用本次会话的实测数据，保留慢任务提醒。
            recent=statistics.median(actual[-3:])
            if estimate_s>=WARN_SECONDS:
                return max(estimate_s,recent)
            return max(recent,estimate_s if not warm and m in MANAGED else 0)
        return estimate_s

    def update_preview(self,*args):
        if self.busy:
            return
        try:
            lo,hi,m,w=self.route()
            # 保留实验基线，当前条件下不可用的方法不参与排序。
            usable=[x for x in ENGINES if not issue(x,lo,hi,w)]
            order=sorted((x for x in usable if x!=ORIGINAL),
                         key=lambda x:self.prediction(x,lo,hi,w))
            order.append(ORIGINAL)
            self.combo.config(values=order)
            reason=issue(m,lo,hi,w)
            parallel=effective_workers(m,lo,hi,w)
            unit="进程" if m in TRIALS else "线程"
            self.pool.state(["disabled" if m in (MEI,PRE,PLAIN) else "!disabled"])
            seconds=self.prediction(m,lo,hi,w)
            msg=f"{hi-lo+1:,} 个整数  ·  {parallel} {unit}  ·  预计{approx(seconds)}"
            if seconds>=WARN_SECONDS:
                msg+="  ·  超过 20 秒，运行前需确认"
            if reason:
                msg=reason+"  请选择其他方法。"
            self.preview.config(text=msg,fg="#A43F25" if reason or seconds>=WARN_SECONDS else MUTED)
        except ValueError as ex:
            self.preview.config(text=str(ex),fg="#A43F25")
        if self.latest is not None and args:
            self.latest=None
            self.copybtn.state(["disabled"])
            self.value.config(text="—")
            self.status.config(text="参数已更新，按回车重新计算。")
            self.timer.config(text="")

    def reset_engine(self):
        if self.busy:
            return
        self.engine.shutdown()
        _meissel_primes.cache_clear()
        self.update_preview()
        self.status.config(text="已清空预计算表。下一次重新启动计算进程，保留历史记录和已编译程序。")

    def export(self):
        if not self.history:
            messagebox.showinfo("实验记录","完成一次计算后即可导出。",parent=self.root)
            return
        path=filedialog.asksaveasfilename(parent=self.root,title="导出实验数据",
            initialfile="prime_results.csv",defaultextension=".csv",filetypes=[("CSV","*.csv")])
        if not path:
            return
        try:
            with open(path,"w",encoding="utf-8-sig",newline="") as f:
                out=csv.writer(f)
                out.writerow(["序号","起点（含）","末个整数（含）","整数个数","方法","并行方式",
                              "设置上限","实际并行上限","素数个数","耗时（秒）","含准备耗时（秒）","运行状态"])
                for i,(a,b,m,w,n,t,total,phase) in enumerate(self.history,1):
                    out.writerow([i,a,b,b-a+1,m,"进程" if m in TRIALS else "线程",w,
                                  effective_workers(m,a,b,w),n,f"{t:.9f}",f"{total:.9f}",phase])
            self.status.config(text="已导出 "+str(len(self.history))+" 条完整实验记录。")
        except OSError as ex:
            messagebox.showerror("无法写入文件",str(ex),parent=self.root)

    def set_busy(self,on):
        self.busy=on
        for w in self.settings+[self.combo,self.pool,self.check]:
            w.state(["disabled" if on else "!disabled"])
        self.abort.state(["!disabled" if on else "disabled"])
        self.copybtn.state(["disabled" if self.latest is None else "!disabled"])

    def start(self):
        if self.busy:
            return
        try:
            lo,hi,m,w=self.route()
        except ValueError as ex:
            messagebox.showwarning("请检查区间",str(ex),parent=self.root)
            return
        reason=issue(m,lo,hi,w)
        seconds=self.prediction(m,lo,hi,w)
        if reason:
            messagebox.showwarning("无法按当前设置运行",reason+"\n请缩小区间或改选菜单中的其他算法。",parent=self.root)
            return
        if seconds>=WARN_SECONDS:
            approved=messagebox.askyesno("预计耗时达到或超过 20 秒",
                f"{m}  ·  {hi-lo+1:,} 个整数\n预计需要{approx(seconds)}，实际耗时可能更长。\n\n"
                "是否继续？运行中可点“停止计算”或按 Esc。",default="no",parent=self.root)
            if not approved:
                self.status.config(text="已取消，本次实验未启动。")
                return
        self.latest=None
        self.set_busy(True)
        self.started=time.perf_counter()
        self.status.config(text=f"正在使用 {m} 计算…")
        self.timer.config(text="")
        self.value.config(text="计算中…")
        self.engine.stop.clear()
        def work():
            def report(msg):
                self.events.put(("status",msg))
            try:
                compiled_now=m in MANAGED and not self.engine.ready
                phase="每次新建池" if m in TRIALS else "Python"
                if m in MANAGED:
                    phase="首次编译" if compiled_now else ("复用进程" if self.engine.proc else "新进程")
                self.engine.prepare(m,lo,hi,report)
                report(f"正在使用 {m} 计算…")
                begin=time.perf_counter()
                n=self.engine.count(m,lo,hi,w,report)
                t=time.perf_counter()-begin
                if not 0<=n<=hi-lo+1:
                    raise RuntimeError("返回值超出区间长度，请检查引擎。")
                self.events.put(("done",(lo,hi,m,w,n,t,time.perf_counter()-self.started,phase)))
            except Cancelled:
                self.events.put(("cancel","已停止。"))
            except Exception as ex:
                self.events.put(("error",str(ex)))
        threading.Thread(target=work,daemon=True).start()

    def poll(self):
        if self.busy:
            waited=time.perf_counter()-self.started
            self.timer.config(text=f"已用 {waited:.1f} 秒")
            if waited>=WARN_SECONDS and not self.engine.stop.is_set():
                self.status.config(text="运行已满 20 秒。可随时点击红色按钮或按 Esc 停止。")
        while not self.events.empty():
            kind,data=self.events.get()
            if kind=="status":
                if not self.engine.stop.is_set():
                    self.status.config(text=data)
                continue
            if self.engine.stop.is_set():
                kind,data="cancel","本次计算已停止。"
            self.set_busy(False)
            self.update_preview()
            if self.closing:
                self.close()
                return
            self.timer.config(text="")
            if kind=="done":
                self.show(data)
            else:
                self.value.config(text="—")
                self.status.config(text=data if kind=="cancel" else "未完成，请检查设置。")
                if kind=="error":
                    messagebox.showerror("无法完成计算",data,parent=self.root)
        self.root.after(15 if self.busy else 45,self.poll)

    def show(self,rec):
        lo,hi,m,w,n,t,total,phase=rec
        prev=next((v for v in reversed(self.history) if v[:2]==(lo,hi)),None)
        if prev and n!=prev[4]:
            self.value.config(text="结果不一致")
            self.status.config(text="请核对算法和区间，本次结果未加入记录。")
            return
        note=f"{m}  ·  {phase}  ·  [{lo:,}, {hi:,}]"
        if prev and t>0:
            note+=f"   ·   同区间速度为上次的 {prev[5]/t:.2f} 倍"
        self.timer.config(text=elapsed_str(t) if phase!="首次编译" else f"计算 {elapsed_str(t)}   /   含编译 {elapsed_str(total)}")
        self.value.config(text=f"{n:,}")
        self.status.config(text=note)
        self.latest=n
        self.copybtn.state(["!disabled"])
        self.table.insert("",0,iid=str(len(self.history)),
                          values=(f"{lo:,} – {hi:,}",f"{n:,}",m,effective_workers(m,lo,hi,w),elapsed_str(t)))
        self.history.append(rec)
        self.update_preview()
        self.table.yview_moveto(0)

    def restore(self,event):
        item=self.table.identify_row(event.y)
        if not self.busy and item:
            lo,hi,m,w,_,_,_,_=self.history[int(item)]
            self.preset(f"{lo:,}",f"{hi:,}",True)
            self.threads.set(str(w))
            self.mode.set(m)

    def copy(self):
        if self.latest is not None:
            self.root.clipboard_clear()
            self.root.clipboard_append(str(self.latest))
            self.copybtn.config(text="已复制")
            self.root.after(1300,lambda:self.copybtn.config(text="复制结果"))

    def cancel(self):
        if self.busy:
            self.engine.stop.set()
            self.abort.state(["disabled"])
            self.status.config(text="正在停止…")

    def close(self):
        if self.busy:
            self.closing=True
            self.cancel()
        else:
            try:
                self.engine.cleanup()
            finally:
                self.root.destroy()


def selftest():
    e=Engine()
    try:
        for method in ENGINES:
            if method in MANAGED and not CSC.is_file():
                continue
            for lo,hi,n in [(1,1,0),(2,2,1),(3,49,14),(0,9999,1229)]:
                e.prepare(method,lo,hi,print)
                if e.count(method,lo,hi,DEFAULT_THREADS,print)!=n:
                    raise RuntimeError("测试失败 " + method)
            print(method,"OK")
        if not CSC.is_file():
            return
        if e.count(LEH,1,10**12,DEFAULT_THREADS,print)!=37607912018:
            raise RuntimeError("Lehmer 测试失败")
        print("10^12 OK")
        for lo,hi in [(0,10**7),(12345,10**8+7),(10**10,10**10+1234567),
                      (999999000001,10**12)]:
            if e.count(LMO,lo,hi,3,print)!=e.count(LEH,lo,hi,3,print):
                raise RuntimeError("两种计数结果不一致")
        print("LMO vs Lehmer OK")
        if e.count(HYB,10**18-999999,10**18,DEFAULT_THREADS,print)!=23918:
            raise RuntimeError("大整数窄区间测试失败")
        print("10^18 short interval OK")
    finally:
        e.cleanup()


if __name__=="__main__":
    mp.freeze_support()
    if sys.argv[1:2]==["--worker"]:
        _,_,name,a,b=sys.argv
        print(count_meissel(int(a),int(b)+1) if name=="mei" else count_presieved(int(a),int(b)+1,name=="pre"))
    elif sys.argv[1:2]==["--test"]:
        selftest()
    else:
        app_root=tk.Tk()
        app=App(app_root)
        app_root.mainloop()
