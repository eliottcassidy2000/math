# No 21-gap high depth-two plateau through a starting prime of 10¹⁴

Let a window of consecutive odd primes, all greater than 7, have half-gaps at most 30. Suppose its full depth-two absolute-difference row is constant c≥15. If the starting prime is at most 10¹⁴, the window has **at most 20 half-gaps**, hence at most 18 cells at depth two. This improves the [21-gap finite ceiling after ruling out the 22-gap patterns](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-depth-two-plateau-prime-wheel-cap30.md#actual-22-gap-exclusion-through-starting-prime-10%C2%B9%E2%81%B4). There is no claim that 20 is attained, no global improvement to the wheel's 22-gap cap, and no conclusion about the leading Gilbreath one.

## Exact finite reduction

The depth-one row lies in [0,29]. Its neighboring entries differ by c and hence are congruent modulo c. Since 2c≥30, at most two distinct entries of that residue can fit. Thus the row alternates a,a+c, and each successive half-gap is the preceding half-gap plus or minus the indicated first-row value. Enumerate both phases and all a,c in range; handle a zero step once. While extending a potential length-21 prefix, for each prime through 23 reject a start class whenever an endpoint would be divisible by that prime. This wheel is exact as a local restriction for starts greater than 500, since every listed endpoint then exceeds the wheel primes. There are four surviving words. All four are twenty-one-gap subwords of the two earlier twenty-two-gap relaxed survivors (the latter are reverses), but they require their own prime tests: a missing endpoint of an extension would not rule out the subword.

For each word, mark the 22 full offsets (including zero). Build allowed classes by CRT through 37, giving modulus 7,420,738,134,810. Sweep to 10¹⁴ in those classes, retaining those that avoid divisor primes through 499. Then test the listed endpoints for proper factors through 10,657. Starts 11–500 are tested separately for proper factors, without first applying any small-prime exclusion.

| DFS word | classes mod primorial(37) | starts before second sieve | survivors through 499 | largest first factor needed |
|---|---:|---:|---:|---:|
| 1 | 4,468,800 | 60,220,806 | 335 | 2969 |
| 2 | 2,085,440 | 28,103,111 | 147 | 10657 |
| 3 | 2,085,440 | 28,102,816 | 162 | 1609 |
| 4 | 4,468,800 | 60,220,825 | 262 | 1789 |

Every candidate has a listed composite endpoint. No assertions of primality or calculations about intervening primes are needed. In a longer plateau the first twenty-one gaps would already be a forbidden prefix. All integer quantities in the replay, including intermediate CRT products and endpoint offsets, are below 2⁵³.

This is the prime-array version of keeping the named cut instead of a pooled score: one cannot reuse the factor of a discarded endpoint. The [rooted-size-change register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) gives the same warning for a marked projection. Here each survivor carries its actual 22 named offsets until a proper factor is exhibited.

## Replay

```js
function scan(ps){
 const mask=ps.map(p=>((1<<p)-1)&~1), counts=Array(24).fill(0), top=[];
 const M=Array(30).fill(0);
 function step(g,z,K,h,b,a,c){
   const v=z+2*h;
   const S=K.map((m,i)=>m&~(1<<((ps[i]-v%ps[i])%ps[i])));
   if(S.some(m=>!m))return;
   g.push(h);
   if(g.length>21)throw Error("counterexample");
   counts[g.length]++; M[c]=Math.max(M[c],g.length);
   if(g.length===21){top.push(g.slice());g.pop();return;}
   const D=b?a+c:a;
   for(const j of new Set([h+D,h-D]))if(j>=1&&j<=30)step(g,v,S,j,1-b,a,c);
   g.pop();
 }
 for(let c=15;c<30;c++)for(let a=0;a+c<30;a++)
   for(let h=1;h<=30;h++)for(let b=0;b<=1;b++)step([],0,mask,h,b,a,c);
 return {M:M.slice(15),top,counts};
}
function crtSweep(gs,N){
 const offset=[0];for(const x of gs)offset.push(offset.at(-1)+2*x);
 const ps=[];for(let p=2;p<=500;p++)if(!ps.some(q=>p%q===0))ps.push(p);
 const A=ps.map(p=>{let x=new Uint8Array(p).fill(1);for(const d of offset)x[(p-d%p)%p]=0;return x});
 let R=[0],W=1;const split=12;
 for(let k=0;k<split;k++){const p=ps[k],z=[];for(const a of R)for(let j=0,x=a;j<p;j++,x+=W)if(A[k][x%p])z.push(x);R=z;W*=p;}
 let totals=new Float64Array(ps.length+1),surv=[];
 for(const r of R){let n=r+Math.max(0,Math.ceil((501-r)/W))*W;
  for(;n<=N;n+=W){
   totals[split]++;
   let k=split;while(k<ps.length&&A[k][n%ps[k]]){totals[++k]++;}
   if(k===ps.length)surv.push(n);
  }
 }
 return {W,residues:R.length,counts:[split,...[29,31,37,41,47,53,97,199,499].map(p=>[p,totals[ps.indexOf(p)+1]])],prefix:totals[split],surv};
}
const G=scan([3,5,7,11,13,17,19,23]).top;
if(G.length!==4)throw Error("pattern count");
const expected=[[4468800,60220806,335,2969],[2085440,28103111,147,10657],[2085440,28102816,162,1609],[4468800,60220825,262,1789]];
const trial=[];for(let p=2;p<=10657;p++)if(!trial.some(q=>q*q<=p&&p%q===0))trial.push(p);
for(const [i,g] of G.entries()){
 const {W,residues,prefix,surv}=crtSweep(g,10**14);
 const O=[0];for(const h of g)O.push(O.at(-1)+2*h);
 let max=0;
 for(const n of [...Array.from({length:490},(_,j)=>11+j),...surv]){
   const d=trial.find(p=>O.some(o=>n+o>p&&(n+o)%p===0));
   if(d===undefined)throw Error("untested start "+n);
   if(n>500)max=Math.max(max,d);
 }
 if(W!==7420738134810||[residues,prefix,surv.length,max].join()!==expected[i].join())
   throw Error("ledger at pattern "+i);
}

```
