# Golay pair joins: the exact off-center cost has no tradeoff with word length

2026-12-12. The [centered-pair word metric](https://github.com/eliottcassidy2000/math/commit/b03bacd2c5b1da7ef80f59cbda973719d4c70ee7) establishes the shortest leaf count and rules out an entirely centered parse of a triple. Here is the optimal intermediate cost over **all** binary parenthesizations, including arbitrarily long words.

Use the eleven centered pair syndromes as leaves. A binary join multiplies the two actual syndromes; charge one if the output of that join has nonzero **decoded** centroid, zero otherwise. The root is counted by the same rule, so there is no root charge for the centered targets below. No rephasing is allowed. This is distinct from carrying an exponent digit, a separate use of the word carry.

**For all 2,047 nonzero syndromes, the minimum off-center cost is achieved by a shortest word.** Extra leaves never reduce the minimum, but can be added one at a time without increasing it. The distribution of optimal cost k is:
```
k          0    1    2    3    4    5    6   7
syndromes 11   55  176  407  671  539  176  12
```
The centered cell has these nine Frobenius types:
```
support        exponent    least leaves    least off-center joins
{0}                 0           11                 7
{1,22}              1            1                 0
{0,1,22}         1151            8                 5
{1,2,20}         1008            6                 4
{1,3,19}           79            5                 3
{1,4,18}         1415            6                 4
{1,5,17}         1917            9                 6
{1,7,15}          177            4                 2
{5,7,11}         1939            7                 4
```
Thus neither cyclic triangle orbit can be joined with only one off-center intermediate; they cost two and four, respectively. Tournament cyclicity alone does not specify the arithmetic join cost.

## A certificate that covers trees of unbounded size

In the cyclic exponent chart modulo 2047, use primitive z=ζ+ζ⁻¹. The leaves are 2^i, 0≤i<11, and a join of x,y has exponent w=x+y mod 2047. Recompute the centered set C by enumerating the 89 decoded supports, rather than using a phase-only proxy. Write costs as pairs (off-center joins, leaves); a join sums both components and adds (1{w∉C},0).

Finalize tentative costs in increasing lexicographic order, relaxing each pair of finalized inputs when the second becomes final. This is a finite dynamic program: in either lexicographic order a parent strictly exceeds each child, since the other child contributes a positive leaf count and all charges are nonnegative. Thus any earliest missed optimum would have had both children finalized before it and would already have been relaxed. Both lexicographic runs reach the full group, since the leaf z alone generates it. An independent Bellman check verifies the inequality for all possible pairs in each objective and the recorded parse proves attainability; no bound on the height of a missed tree is used.

Optimizing joins first and leaves first gives the **same pair at every target**. The leaf-first numbers also reproduce the exponent's binary weight (eleven for the identity). Beyond the shortest length, replace a pair leaf by the product of two equal centered pairs from the preceding Frobenius phase. This adds one leaf and one centered internal node, preserves the same syndrome and costs zero. Consequently the optimum cost remains exactly constant at *every* permissible larger leaf count.

For example the centered triple {1,7,15} is z^177. A four-leaf optimal bracketing uses ((z^128·z)·(z^32·z^16)). The two child joins are off-center and the final join returns exactly to center. The identity z^0 is not a free nullary word in this question; the cost seven is for a nonempty pair product.

## Replay

```js
const N=2047,poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const zeta=[1];for(let i=0;i<22;i++){let t=zeta.at(-1)<<1;if(t>>11)t^=poly;zeta.push(t);}
const z=zeta[1]^zeta[22];
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>11)a^=poly;}return c;}
const log=Array(2048).fill(-1);for(let i=0,w=1;i<N;i++,w=mul(w,z))log[w]=i;
const zero=Array(N).fill(false),orbit=[];
for(let a=0;a<23;a++){
 if(a===0)zero[log[zeta[a]]]=true;
 for(let b=a+1;b<23;b++){
  if((a+b)%23===0)zero[log[zeta[a]^zeta[b]]]=true;
  for(let c=b+1;c<23;c++)if((a+b+c)%23===0)zero[log[zeta[a]^zeta[b]^zeta[c]]]=true;
 }
}
const leaves=Array.from({length:11},(_,i)=>1<<i);
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const add=(x,y)=>(x+y)%N;
function opt(firstCarry){
 const q=Array(N).fill(null),done=[],fixed=Array(N).fill(false),witness=Array(N).fill(null);
 const lt=(a,b)=>a&&(!b||(firstCarry?a[0]-b[0]||a[1]-b[1]:a[1]-b[1]||a[0]-b[0])<0);
 for(const x of leaves)q[x]=[0,1];
 for(let i=0;i<N;i++){
  let u=-1;
  for(let j=0;j<N;j++)if(!fixed[j]&&q[j]&&(u<0||lt(q[j],q[u])))u=j;
  if(u<0)throw Error("unreachable");
  fixed[u]=true;done.push(u);
  for(const v of done){
    const x=add(u,v),a=[q[u][0]+q[v][0]+(+!zero[x]),q[u][1]+q[v][1]];
    if(lt(a,q[x])){if(fixed[x])throw Error("late");q[x]=a;witness[x]=[u,v];}
  }
 }
 return [q,witness];
}
function exp(A){return log[A.reduce((s,i)=>s^zeta[i],0)];}
const Ts=[[0],[1,22],[0,1,22],[1,2,20],[1,3,19],[1,4,18],[1,5,17],[1,7,15],[5,7,11]];
const [a,wa]=opt(true),[b,wb]=opt(false);
const table=Ts.map(A=>[A,exp(A),a[exp(A)],b[exp(A)]]);
const ck=p=>{if(!p)throw Error("certificate failed")};
ck(log.slice(1).every(i=>i>=0)&&zero.filter(Boolean).length===89);
const by=Array(8).fill(0),lt=(x,y)=>x[0]<y[0]||x[0]===y[0]&&x[1]<y[1];
for(let w=0;w<N;w++){
 ck(a[w].join()===b[w].join());
 ck(a[w][1]===(w?pc(w):11));
 by[a[w][0]]++;
 if(wa[w]) {
   const [u,v]=wa[w];
   ck(add(u,v)===w&&a[u][0]+a[v][0]+ +!zero[w]===a[w][0]&&a[u][1]+a[v][1]===a[w][1]);
 } else ck(leaves.includes(w)&&a[w].join()==="0,1");
}
for(let u=0;u<N;u++)for(let v=0;v<N;v++){
 const w=add(u,v);
 ck(!lt([a[u][0]+a[v][0]+ +!zero[w],a[u][1]+a[v][1]],a[w]));
}
ck(by.join()==="11,55,176,407,671,539,176,12");
console.log(table,by);
```

This is a finite marked gluing calculation. It does not assert that rephasing or forgetting the centroid preserves the same optimal joins, or give an absolute shtuka.
