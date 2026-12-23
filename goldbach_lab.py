"""哥德巴赫分解实验 · Python 3.10+，纯标准库，直接运行打开中文界面。
命令行示例：python goldbach_lab.py --limit 10000000 --compare
检查 4 到 N（含）之间的每个偶数，寻找 2p <= n 的最小素数 p，使 n-p 也是素数。
完整扫描只证明给定有限区间。分解不存在时返回该数，不假设无限搜索必定成功。
"""
from collections import Counter
from dataclasses import dataclass
from math import isqrt
from time import perf_counter
import argparse
import csv
import queue
import threading

LIMIT = 100_000_000  # 此版本在内存里保留完整奇数筛，限定实验规模
BLOCK = 1 << 18
CUTOFF = 997
BINARY = bytes.maketrans(b"\x00\x01", b"01")


@dataclass
class Run:
    method: str
    upper: int
    counts: Counter
    example: dict
    sieve_time: float = 0
    elapsed: float = 0
    failed: int = 0
    tail: int = 0

    @property
    def hardest(self):
        return max(self.counts, default=0)

    def covered(self, bound):
        return sum(c for p,c in self.counts.items() if p <= bound)


class Stopped(Exception):
    pass


def check(stop):
    if stop is not None and stop.is_set():
        raise Stopped()


def sieve(end, stop=None):
    # 下标 j 存放奇数 2*j+1。偶数 4 单独处理，所以无需存储 2。
    size = (end+1)//2
    flags = bytearray(b"\x01") * size
    flags[0] = 0
    for p in range(3, isqrt(end)+1, 2):
        check(stop)
        if flags[p//2]:
            start = p*p//2
            flags[start::p] = bytearray(len(range(start, size, p)))
    return flags


def mask_for_primes(flags, hi, first):
    """压成整数。第 i 位代表 first+2*i 是否为素数。"""
    last = (hi-3)//2
    return int(flags[first//2:last+1][::-1].translate(BINARY), 2)


def matched_groups(lo, hi, flags, candidates, stop):
    """每次产生 (最小加数, 对应偶数位图)，位 i 对应 lo+2*i。"""
    size = (hi-lo)//2+1
    first = max(1, lo-candidates[-1])
    primes = mask_for_primes(flags, hi, first)
    pending = (1 << size)-1
    last_p = 1
    for p in candidates:
        check(stop)
        if p*2 > hi:
            break
        offset = (lo-p-first)//2
        shifted = primes >> offset if offset >= 0 else primes << -offset
        hits = pending & shifted
        # 去除 p > n/2 的候选，只保留按从小到大顺序出现的第一个解。
        skip = max(0, p-lo//2)
        if skip:
            hits &= ~((1 << skip)-1)
        last_p = p
        if hits:
            pending ^= hits
            yield p, hits
        if not pending:
            return
        # 剩余极少时，逐项检查比反复移位整块更便宜。
        if pending.bit_count() <= 16:
            break
    if pending:
        yield -last_p, pending


def run(end, method="位图批量", stop=None, report=None, block=BLOCK, cutoff=CUTOFF):
    if not 4 <= end <= LIMIT:
        raise ValueError(f"上界请输入 4 到 {LIMIT:,} 之间的整数。")
    if method not in ("位图批量", "逐个枚举") or block < 1 or cutoff < 3:
        raise ValueError("方法或参数不合法。")
    check(stop)
    upper = end - end%2
    if report:
        report("正在生成奇素数表…")
    start = perf_counter()
    flags = sieve(upper, stop)
    result = Run(method, upper, Counter({2:1}), {2:4})
    candidates = [p for p in range(3, min(cutoff,upper)+1, 2) if flags[p//2]]
    result.sieve_time = perf_counter()-start
    started = perf_counter()
    last_report = 0
    for lo in range(6, upper+1, 2*block):
        check(stop)
        hi = min(upper,lo+2*(block-1))
        if method=="位图批量":
            tail = 0
            for p, hits in matched_groups(lo,hi,flags,candidates,stop):
                if p < 0:
                    tail, after = hits, -p
                    break
                result.counts[p] += hits.bit_count()
                if p not in result.example:
                    result.example[p] = lo+2*((hits & -hits).bit_length()-1)
            if tail:
                result.tail += tail.bit_count()
                while tail:
                    check(stop)
                    bit = tail & -tail
                    n = lo+2*(bit.bit_length()-1)
                    tail ^= bit
                    # 截止值只是批处理的切换点，剩余偶数一直搜到 n/2。
                    for p in range(after+2,n//2+1,2):
                        if p%8192 == 1:
                            check(stop)
                        if flags[p//2] and flags[(n-p)//2]:
                            result.counts[p]+=1
                            result.example.setdefault(p,n)
                            break
                    else:
                        result.failed=n
                        return result
        else:
            for n in range(lo,hi+1,2):
                if n%4096 == 0:
                    check(stop)
                found = 0
                for p in candidates:
                    if p*2>n:
                        break
                    if flags[(n-p)//2]:
                        found=p
                        break
                if not found:
                    for p in range(candidates[-1]+2,n//2+1,2):
                        if p%8192 == 1:
                            check(stop)
                        if flags[p//2] and flags[(n-p)//2]:
                            found=p
                            break
                if not found:
                    result.failed=n
                    return result
                result.counts[found]+=1
                result.example.setdefault(found,n)
        if report and perf_counter()-last_report > 0.12:
            report(f"{method}   ·   已处理至 {hi:,}   ·   {hi/upper:.1%}")
            last_report=perf_counter()
    result.elapsed=perf_counter()-started
    if sum(result.counts.values()) != upper//2-1:
        raise RuntimeError("分组总数与偶数总数不符。")
    if upper>=6 and result.counts[3]!=flags.count(1,0,(upper-2)//2):
        raise RuntimeError("最小加数 3 的计数与奇素数表不符。")
    return result


def details(r):
    if r.failed:
        return f"未找到 {r.failed:,} 的分解，请独立复核筛表与程序。"
    p=r.hardest
    n=r.example[p]
    return (f"{r.method}  |  筛表 {r.sieve_time:.4f} 秒  ·  分解 {r.elapsed:.4f} 秒  ·  "
            f"合计 {r.elapsed+r.sieve_time:.4f} 秒\n"
            f"已覆盖 {sum(r.counts.values()):,} 个偶数。最小加数最高达到 {p:,}，首例 "
            f"{n:,} = {p:,} + {n-p:,}。")


def verify(results):
    a,b=results
    if a.failed or b.failed or a.counts!=b.counts or a.example!=b.example:
        raise RuntimeError("分组结果不一致或存在未分解的偶数，不能比较速度。")
    fast,slow=sorted(results,key=lambda t:t.elapsed)
    return f"各组数量与首个样例均一致。仅比较分解阶段，{fast.method}的速度为另一方法的 {slow.elapsed/max(fast.elapsed,1e-12):.2f} 倍。"


def gui():
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    root=tk.Tk()
    root.title("哥德巴赫实验室 · 最小素数加数")
    root.minsize(840,630)
    navy,teal,muted,bg="#142E46","#116759","#496278","#EFF4F6"
    root.configure(bg=bg)
    font="Microsoft YaHei UI"
    style=ttk.Style()
    style.theme_use("clam")
    style.configure(".",font=(font,10))
    style.configure("TButton",padding=(12,7))
    style.configure("Go.TButton",background=teal,foreground="white")
    style.configure("Stop.TButton",background="#A9372B",foreground="white")
    for name,color in [("Go","#0B5349"),("Stop","#8E2C22")]:
        style.map(name+".TButton",background=[("disabled","#B9C3C7"),("active",color)])
    style.configure("Treeview",font=(font,10),rowheight=28,background="white",
                    fieldbackground="white",foreground=navy)
    style.configure("Treeview.Heading",background="#DCE7EB",foreground=navy,padding=6)
    def panel(parent,color,**kwargs):
        f=tk.Frame(parent,bg=color,**kwargs)
        return f
    def label(parent,text,size=10,color=muted,bold=False,**kwargs):
        return tk.Label(parent,text=text,font=(font,size,"bold" if bold else "normal"),
                        bg=parent["bg"],fg=color,anchor="w",justify="left",**kwargs)
    top=panel(root,navy,padx=22,pady=13)
    top.pack(fill="x")
    label(top,"哥德巴赫实验室",16,"white",True).pack(side="left")
    label(top,"每个偶数只记一次，找出最小的素数加数 p",10,"#C3E9E1").pack(side="right")
    box=panel(root,"white",padx=16,pady=13)
    box.pack(fill="x",padx=18,pady=(14,8))
    a=tk.StringVar(value="10,000,000")
    bound=tk.StringVar(value="997")
    mode=tk.StringVar(value="两种方法对照")
    row=panel(box,"white")
    row.pack(fill="x")
    args=[]
    for i,(title,var,width,choices) in enumerate([
        ("上界 N（含，最多 1 亿）",a,19,("100,000","1,000,000","10,000,000","100,000,000")),
        ("关注的加数上限 B",bound,13,("7","31","97","199","499","997","1093")),
        ("实验方法",mode,16,("位图批量","两种方法对照","逐个枚举"))]):
        row.columnconfigure(i,weight=1)
        label(row,title,9).grid(row=0,column=i,sticky="w")
        w=ttk.Combobox(row,textvariable=var,width=width,values=choices,
                       state="readonly" if i==2 else "normal")
        w.grid(row=1,column=i,sticky="ew",padx=(0,10),pady=(6,0))
        args.append(w)
    go=ttk.Button(row,text="开始 ↵",style="Go.TButton")
    go.grid(row=1,column=3,padx=(0,6))
    cancel=ttk.Button(row,text="停止 Esc",style="Stop.TButton",state="disabled")
    cancel.grid(row=1,column=4)
    progress=label(box,"B 仅用于查看覆盖率。超过 B 的余项仍会继续寻找，直到找到分解或查到一半。",9)
    progress.pack(anchor="w",pady=(9,0))
    result=panel(root,"#DDF1EC",padx=16,pady=10)
    result.pack(fill="x",padx=18)
    summary=label(result,"试试 B = 997，看看有多少个偶数需要更大的加数。",12,teal,True)
    summary.pack(anchor="w")
    stat=label(result,"计时分开记录建筛和分解。两种方法都从头建筛。",10,navy,wraplength=800)
    stat.pack(anchor="w",pady=(6,0))
    line=panel(root,bg,padx=18,pady=7)
    line.pack(fill="x")
    label(line,"按最小加数 p 分组",11,navy,True).pack(side="left")
    save=ttk.Button(line,text="导出 CSV",state="disabled")
    save.pack(side="right")
    remaining=tk.BooleanVar(value=False)
    toggle=tk.Checkbutton(line,text="只看超过 B 的分组",variable=remaining,bg=bg,
                          font=(font,10),fg=muted,activebackground=bg)
    toggle.pack(side="right",padx=12)
    frame=panel(root,"white")
    frame.pack(fill="both",expand=True,padx=18)
    table=ttk.Treeview(frame,columns=("p","num","sum","left","example"),show="headings",height=10)
    for key,title,width in zip(table["columns"],("最小加数 p","该组偶数个数","累计覆盖率","还剩多少个","首个分解样例"),(108,136,152,135,250)):
        table.heading(key,text=title,anchor="center")
        table.column(key,width=width,anchor="center")
    scroll=ttk.Scrollbar(frame,command=table.yview)
    scroll.pack(side="right",fill="y")
    table.configure(yscrollcommand=scroll.set)
    table.pack(fill="both",expand=True)
    label(root,"只验证 4 至 N 之间的偶数。有限范围内全部成立，不能证明猜想对所有偶数都成立。",9).pack(pady=9)
    messages=queue.Queue()
    stop=threading.Event()
    history=[]
    state={"busy":False,"closing":False}
    def read_int(s):
        return int(s.strip().replace(",","").replace("，",""))
    def groups(r):
        total=r.upper//2-1
        cumulative=0
        for p in sorted(r.counts):
            n=r.example[p]
            cumulative+=r.counts[p]
            yield p,r.counts[p],cumulative/total,total-cumulative,n,n-p
    def refresh(*_):
        if not history:
            return
        r=history[0]
        try:
            b=read_int(bound.get())
            if b<2: raise ValueError
        except ValueError:
            summary.config(text="请输入不小于 2 的整数 B。")
            return
        total=r.upper//2-1
        n=r.covered(b)
        summary.config(text=f"N = {r.upper:,}    ·    p ≤ {b:,} 覆盖 {n:,} / {total:,} 个    ·    剩余 {total-n:,} 个")
        table.delete(*table.get_children())
        for p,c,rate,left,v,q in groups(r):
            if not remaining.get() or p>b:
                table.insert("","end",values=(p,f"{c:,}",f"{rate:.7%}",f"{left:,}",f"{v:,} = {p:,} + {q:,}"))
    def export():
        if not history: return
        filename=filedialog.asksaveasfilename(parent=root,defaultextension=".csv",
            initialfile="goldbach_results.csv",filetypes=[("CSV","*.csv")])
        if not filename:return
        try:
            with open(filename,"w",encoding="utf-8-sig",newline="") as f:
                out=csv.writer(f)
                out.writerow(["偶数上界","方法","最小加数p","该组数量","累计覆盖率","剩余数量","首例偶数","对应q","筛表秒","分解秒"])
                for r in history:
                    for p,c,rate,left,v,q in groups(r):
                        out.writerow([r.upper,r.method,p,c,f"{rate:.10f}",left,v,q,r.sieve_time,r.elapsed])
        except OSError as exc:
            messagebox.showerror("导出失败",str(exc),parent=root)
    def setbusy(on):
        state["busy"]=on
        for w in [go,*args]: w.state(["disabled" if on else "!disabled"])
        cancel.state(["!disabled" if on else "disabled"])
        save.state(["disabled" if on or not history else "!disabled"])
    def launch(event=None):
        if state["busy"]:return
        try:
            n=read_int(a.get())
            if not 4<=n<=LIMIT or read_int(bound.get())<2: raise ValueError
        except ValueError:
            messagebox.showwarning("检查参数","请输入 4 到 1 亿之间的上界，B 至少为 2。",parent=root)
            return
        methods=("位图批量","逐个枚举") if mode.get()=="两种方法对照" else (mode.get(),)
        estimate=n*(6e-7 if "逐个枚举" in methods else 2e-8)
        if estimate>=20 and not messagebox.askyesno("预计超过 20 秒",
                f"含逐个枚举，保守估计约 {estimate:.0f} 秒，实际时间因负载而异。继续吗？",
                default="no",parent=root):
            return
        history.clear()
        table.delete(*table.get_children())
        summary.config(text="正在寻找每个偶数的第一组素数分解…")
        stat.config(text="可随时按 Esc 停止。")
        stop.clear()
        setbusy(True)
        def work():
            try:
                results=[]
                for m in methods:
                    r=run(n,m,stop,lambda s:messages.put(("status",s)))
                    if r.failed: raise RuntimeError(details(r))
                    results.append(r)
                note=verify(results) if len(results)==2 else "已核对总数和最小加数为 3 的分组。"
                messages.put(("done",(results,note)))
            except Stopped:
                messages.put(("error","已停止，未把部分结果计入统计。"))
            except Exception as exc:
                messages.put(("error",str(exc)))
        threading.Thread(target=work,daemon=True).start()
    def abort(event=None):
        if state["busy"]:
            stop.set()
            cancel.state(["disabled"])
    def close():
        if state["busy"]:
            state["closing"]=True
            abort()
        else:root.destroy()
    def poll():
        while not messages.empty():
            kind,data=messages.get()
            if kind=="status":
                progress.config(text=data)
                continue
            if state["closing"]:
                root.destroy()
                return
            if kind=="done" and not stop.is_set():
                results,note=data
                history.extend(results)
                progress.config(text=note)
                lines=[details(r).splitlines()[0] for r in results]
                lines.append(details(results[0]).splitlines()[1])
                stat.config(text="\n".join(lines))
                refresh()
            else:
                summary.config(text="本次实验未完成")
                stat.config(text=data if kind=="error" else "已停止。")
                progress.config(text="可重新开始。")
            setbusy(False)
        root.after(60,poll)
    go.config(command=launch)
    cancel.config(command=abort)
    save.config(command=export)
    toggle.config(command=refresh)
    bound.trace_add("write",refresh)
    root.bind("<Return>",launch)
    root.bind("<Escape>",abort)
    root.protocol("WM_DELETE_WINDOW",close)
    root.after(60,poll)
    root.mainloop()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description="有限区间的哥德巴赫分解实验")
    parser.add_argument("--limit",type=int,help="检查上界，省略则打开图形界面")
    parser.add_argument("--compare",action="store_true",help="同时运行逐个枚举")
    args=parser.parse_args()
    if args.limit is None:
        gui()
    else:
        results=[run(args.limit)]
        if args.compare:results.append(run(args.limit,"逐个枚举"))
        for r in results:print(details(r))
        if args.compare:print(verify(results))
