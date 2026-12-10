# Erdős #7: keep the mixed cuts in the two-25 leaf

**PROVED, restricted.** In the [two-25 seven-extra chart](erdos7_two_25s_force_double_49_erdos_20261210.md), the union cut by 175 and 245 has at least \(44\) atoms of mass \(1/6125\) in the surviving early grid. In particular, if 245 is on the narrow row, 175 must cut a whole five-way suffix branch in an untouched column, and the two labels must be disjoint on the early grid. An exact digit-fiber comparison leaves only the wide-row placement of 245 in the very column cut by 49, and only ten normalized 175 choices. [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) remains open.

## 1. Strengthen the mixed union floor

Continue the unchanged marked bank of the preceding note from stage 83 through 397, retaining its same \(\delta_p\) schedule, its same mixed-radix flags, and its same downward rounding. The extension only increases the certified saving. Its saving is \(4614227301195590657124/10^{24}\). The old scalar numerator is \(921822321891537172835507/10^{24}\) per conditional unit. The early grid has mass \(568/6125\), and the old smooth floor is
\[
L=568/6125-27/(49\cdot500)-34/(125\cdot294)-(1/24-1/35).
\]
Thus \(L+1/175+1/245-J\le (568/6125)\cdot t-s\) is necessary, giving \(6125J>40\) exactly. The integrality of \(6125J\) alone gives 41.

For the stronger discrete conclusion, use digits \((r,d,h,c,u)\). The row \(r=0\) is wide and occurs only in double columns 0 and 1. Row \(r=1\) is narrow and has \(d=0\) with all five \(h\), or \(d=1\) with \(h\ne0\), in all four columns. The 49 cut forbids \(c=u=0\). A cut at 175 fixes \((r,d,c)\); one at 245 fixes \((r,c,u)\). The wide row's second digits may be permuted at will, so use \(d=4\) for a wide 175 cut. Independently each column's \(u\)-digits may be permuted, fixing the forbidden digit where present, so use \(u=1\) for 245. These are prefix-tree relabelings; every congruence test remains a single prescribed digit prefix on each prime. Each atom includes its entire higher-digit tail.

For a narrow 245 cut the 245 restriction has exactly nine atoms. Any 175 cut has at most 35 atoms; in column 0 or in the punctured second-digit branch it has at most 30. If both cuts meet the same original row and column and the 175 cut has 35 atoms, their intersection has five atoms. Thus the only way to reach at least 41 with 245 narrow is a full 35-atom 175 cut in an untouched column, disjoint from the 245 cut. Its union has 44 atoms. With 245 wide, its cut has 25 atoms; the possible nonzero 175 counts are \(24,28,30,35\). Even if both meet, the intersection is at most five, so the union is at least 44. This also shows why there are no possible counts from 41 through 43. In the normalized enumeration there are 33 placements satisfying the new floor, with counts \(44,49,50,53,55,60\).

## 2. Compress a mask one digit at a time, leaving the marked row last

Let \(\Phi\) be increasing and convex. On a single digit fiber, fix all other digits and keep only a subset \(S\) of the digit values. Each term in the weighted tag sum is either constant on this fiber or concentrated at one value of its varying digit. The constant terms give a common baseline \(B\). If \(|S|=m>0\), replace \(S\) by the first \(m\) digit values and move every digit-dependent term to value zero; even terms outside \(S\) may be moved in. This can only increase the sum of the \(\Phi\) values, because the function \(t\mapsto\Phi(B+t)-\Phi(B)\) is nonnegative and superadditive on nonnegative inputs. Empty fibers stay empty. Repeat independently on each digit coordinate. Previously changed terms still have the form of a nonnegative coefficient times prescribed digits, so the same argument applies at the next coordinate. This needs no pristine target admitted on every fiber. It applies conditional on all higher digits, which are uniformly measured on each atom.

Use the usual late-prime distortion and conditional comparison from the [marked shallow-leaf proof](erdos7_single_seven_repeat_closed_erdos_20261210.md), first comparing preceding late coordinates, and then fixing their comparison depths. The early loss integrand is the increasing convex hinge \(\Phi(a)=(a-\delta_p)_+/(1-\delta_p)\) of the sum of weighted available tags. From the *actual* grid remove the two smooth labels 175 and 245 before doing these moves. Compress \(d,h,c,u\) separately, leaving the first 5-row digit \(r\) last. The marked terms \(5dp^j\) (with the late cofactor \(d\) as in the prior marked bank, not the grid digit \(d\)) do not involve any of the four moved early digits. They stay on their original row during those moves.

At the last move, if both physical rows survive at a suffix, put all its row-dependent terms on virtual row zero for an upper bound. If just one row survives, move it to virtual row zero but **do not add marked terms from the other row**. With neither row active there is no contribution. The baseline fully compressed law consequently uses the usual divisor count bound; on the two exclusive-row banks it is missing the marked terms of the opposite physical row. This uses a single allocation of marks over both banks. The same directed min-cut as before lower-bounds the combined clipped saving. The marked banks here are recalculated from the actual excised mask, so their savings are not imported from the old unexcised grid.

The final digit law can be read atom by atom. On the 5-axis, the first nonzero digit among \((r,d,h)\) fixes \(E_5\) to 0, 1, or 2; if all three are zero then \(E_5=3+\mathrm{Geom}(1-1/5)\), where the geometric law has support starting at zero. Similarly \((c,u)\) gives 0, 1, or \(2+\mathrm{Geom}(1-1/7)\). The higher digits on the two axes are independent. Record the \((4\times3)\) counts for all atoms and for the two exclusive-row banks just before the final move (with virtual row zero in the banks). The same upper scalar and lower clipped replays use these three mixtures. The new smooth floor is still \(L+1/175+1/245-J\): the two mixed labels are now paid at their actual union, once, and the previous allowance for the remaining smooth primaries is retained.

## 3. The 245 class cannot lie on the narrow row or the untouched double column

If 245 lies on the narrow row, it removes one of the narrow row's allowable \(27\) second-7 atoms at **every** 5-suffix in that row. The wide row has at most \(13\) atoms in the 7-axis to begin with. Every remaining pure power of 5 can therefore hit at most \(26/49\) of its original absolute mass in either row. The pure-5 charge \(27/(49\cdot500)\) improves to \(26/(49\cdot500)\). Reprice just this allowance; it is separate from the cut savings.

There are 14 distinct sets of mixtures among the 33 candidate placements when the four nonrow digit coordinates are permuted before the row move. For each placement, any such order giving a contradiction suffices. Use the scalar replay through \(10^6\), its analytic tail, and the marked bank through 83. Fourteen placements close without the refined pure-5 charge; nine more close with it. The smallest positive best margin in the 23 exclusions exceeds \(26/10^6\) in absolute Haar mass. Every placement with narrow 245, and every placement with wide 245 on column 1, is excluded.

Only 10 normalized placements remain: 245 lies on the **wide row of the 49-cut double column** with \(u\ne0\). In that case 175 can occupy either wide column, any of the narrow row's four columns on its full branch, or any of those four columns on its punctured branch. Neither the two-25 chart nor the separate double-35 charts are fully closed.

## Exact replay

Run the block below with Node.js from the repository root. It uses the prior 49 note's immutable recurrence as a dependency, extends its existing bank through 397 to certify the 41-atom bound, then checks the new mixtures. The base scalar and clip bounds use opposite rounding as in the dependency. Run time is several minutes.

~~~js
const fs = require("node:fs");
const source = fs.readFileSync(process.argv[2] || "05-knowledge/results/erdos7_two_25s_force_double_49_erdos_20261210.md","utf8");
const replay = source.split("~~~js\n")[1].split("~~~")[0]
  .split("const A=25n,B=9n,den=6125n;\nconst mixture=")[0];
const [Grid0,Clip0,extend0] = new Function(replay+"\nreturn [Grid,Clip,extend];")();
const tracked=[[11,3],[13,3],[17,3],[19,2],[23,2],[29,2],[31,2],[37,2]];
const W=10n**24n;
const oldSave=Clip0.replay(Clip0.table,300,330,25n,9n,true,397,tracked,3).total;
if(oldSave!==4614227301195590657124n) throw Error("old saving");
const oldT=921822321891537172835507n; // already certified in the source note
// Units for these fractions are absolute Haar mass, not conditional mass.
const f=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const lo = [f(27,49*500),f(34,125*294),sub(f(1,24),f(1,35))].reduce(add,f(0));
const bill=add(f(1,175),f(1,245));
const Jlo=sub(add(sub(f(568,6125),lo),bill),sub(f(568n*oldT,6125n*W),f(oldSave,W)));
if(6125n*Jlo[0]<=40n*Jlo[1]) throw Error("union floor");
const shapes = new Function(`const dim=[2,5,5,4,7],str=[1,2,10,50,200],L=1400;
const idx=(r,d,h,c,u)=>r+2*d+10*h+50*c+200*u;
const digits=Array.from({length:L},(_,i)=>str.map((s,j)=>Math.floor(i/s)%dim[j]));
let base=[];
for(let i=0;i<L;i++){
 const [r,d,h,c,u]=digits[i];
 if(c===0&&u===0)continue;
 if(r===0?c<2:(d===0||(d===1&&h!==0)))base.push(i);
}
const permutations=a=>!a.length?[[]]:a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(q=>[x,...q]));
const orders=permutations([0,1,2,3,4]);
const compress=(x,j)=>{
 const m=new Uint8Array(L),s=str[j];
 for(const i of x)m[i-digits[i][j]*s]++;
 const y=[];for(let i=0;i<L;i++)for(let d=0;d<m[i];d++)y.push(i+d*s);
 return y;
};
const specs=x=>{
 const group=Array(12).fill(0);
 for(const i of x){
  const [r,d,h,c,u]=digits[i];
  const e=r?0:d?1:h?2:3,f=c?0:u?1:2;
  group[e*3+f]++;
 }
 return group;
};
const good=[];
const a=Array.from({length:4},(_,c)=>[[0,4,c],[1,0,c],[1,1,c]]).flat().filter(([r,,c])=>r||c<2);
const b=Array.from({length:4},(_,c)=>[[0,c,1],[1,c,1]]).flat().filter(([r,c])=>r||c<2);
let uniq = new Map();
function summary(x, os=orders){
 const all=new Map(); for(const o of os){let z=x;for(const j of o)z=compress(z,j);const sp=specs(z),key=sp.join(",");all.set(key,o);}
 return all;
}
for(const A of a)for(const B of b){
 const x=base.filter(i=>{const [r,d,,c,u]=digits[i];return !((r===A[0]&&d===A[1]&&c===A[2])||(r===B[0]&&c===B[1]&&u===B[2]));});
 const J=base.length-x.length;if(J<38)continue;
 const K=new Map();
  for(const o of orders.filter(o=>o[4]===0)){
    let v=x;for(const j of o.slice(0,4))v=compress(v,j);
    const S=new Set(v), both=[[],[]];
    for(const i of v)if(!S.has(i^1))both[i&1].push(i&~1);
    const sp=specs(compress(v,0)), mk=both.map(specs);
    const key=sp.join(",")+";"+mk.map(q=>q.join(",")).join(";");
    K.set(key,o);
  }
 for(const [k,v] of K)uniq.set(k,k.split(",").map(Number));
 good.push({A,B,J,K:[...K]});
}
return {base:base.length,bas:[...summary(base)],unique:[...uniq.values()],good};`)();
if(shapes.base!==568)throw Error("base mask");
const live=shapes.good.filter(o=>o.J>=41);
if(live.length!==33||Math.min(...live.map(x=>x.J))!==44)
  throw Error("normalized shapes");
const mode=`const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=> mode===(p===5n?3:2)?shifted(p,BigInt(mode+1),m):frac(BigInt(mode+1)**BigInt(m));
const prob=(mode,p,i)=> mode===(p===5n?3:2)?i<mode?frac(0n):frac(p-1n,p**BigInt(i-mode+1)):frac(i===mode?1n:0n);
`;
let engines = replay.split("const Clip=(()=>{");
engines[0]=engines[0].replace(/const acc=.*?(?=const Href)/s,mode);
engines[1]=engines[1].replace(/const acc=.*?(?=const R=tracked)/s,mode)
  .replace("capP,tracked,J=3){","capP,tracked,J=3,Banks=[]){")
  .replace(/let V=\[\[\[7n.*?(?=\.map\(m=>)/s,"let V=Banks");
const [Grid,Clip,extend]=new Function(engines.join("const Clip=(()=>{")+"\nreturn [Grid,Clip,extend];")();
const calc = key => key.split(";").map(q=>q.split(",").map((z,i)=>
  [BigInt(z),Math.floor(i/3),i%3]).filter(t=>t[0]));
function margin(key){
 const m=calc(key),q=Grid.replay(Grid.table,300,330,0n,0n,125n,m[0]);
 const s=Clip.replay(Clip.table,300,330,0n,0n,true,83,tracked,3,m.slice(1)).total;
 const a=sub(add(f(q.Href,6125),bill),lo);
 const b=sub(f(q.Href*(q.T+extend(q.m3)),6125n*W),f(s,W));
 return sub(a,b);
}
const memo=new Map();
const left=[];
let raw=0, count=0;
for(const o of live) {
 const margins=o.K.map(([key])=>{
  if(!memo.has(key))memo.set(key,margin(key));
  return memo.get(key);
 });
 const closes=margins.some(x=>x[0]>0n);
 if(closes)raw++;
 const credit=o.B[0]===1?f(1,24500):f(0);
 const checks=margins.map(m=>add(m,credit));
 if(checks.some(([a,b])=>a>0n)){
  count++;
  if(!checks.some(([a,b])=>a*1000000n>26n*b))throw Error("margin");
 }else left.push(o);
}
if(memo.size!==14||raw!==14||count!==23||left.length!==10||
  left.some(o=>o.B.join(",")!=="0,0,1"))
  throw Error("unexpected placements");
console.log({beforePure5Credit:raw,excluded:count,left:left.map(o=>o.A)});
~~~
