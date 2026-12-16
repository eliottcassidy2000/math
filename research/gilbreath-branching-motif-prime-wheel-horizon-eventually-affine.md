# The free two-motif wheel has an eventually affine first-filling horizon

The [fixed-motif circular-gap clock](https://github.com/eliottcassidy2000/math/blob/9ebe8b01b5a7ab29ae419898184ef82b992f2768/research/ramanujan-gilbreath-repeated-mixed-pascal-wheel-clock.md) repeats one motif. Here at *each* copy choose either of the two [shared-origin width-eight completions](https://github.com/eliottcassidy2000/math/blob/0d92ccb654518d444c3445776ccceb10fd2553dc/research/gilbreath-third-mask-two-possible-continuations-shared-origin.md), independently. Require **one origin safe for every resulting word**, not a new origin for each word. Each motif's own two internal depth-eight hits persist; there is no all-seam requirement between motifs.

Divide the physical gaps by 10 for the following calculation. The two advances are **504 and 1032**. Let h(p) be the smallest number of motifs for which the union over all word choices fills the p wheel. For every prime (p>100000),
```
h(p) = 3 floor(p/1032) + J[p mod 1032],
```
where the integer offset table (J) has the explicit finite formula below. Thus (h(p)=p/344+O(1)). This is not the horizon of a specific repeated motif, and it is not a consecutive-prime construction.

## The exact wheel clock

Let A,F be the respective sets of prefix offsets in one motif, including endpoints, and S their union. The offsets after allowing up to R motifs in any order are exactly
```
S + {504a+1032b : a,b≥0, a+b≤R−1}.
```
Indeed a and b count the full motifs before the currently visited block; arbitrary order gives the same offset. Equivalently, on a finite wheel do a multi-source breadth-first search from S along the two directed advances. The hitting horizon is one more than the last shortest-path distance, or infinite if some residue is unreachable. This treats zero advances and overlapping starts without exceptions.

For a finite R, scale only by the product of primes with (h(p)\le R): a unit scaling cannot unfill a wheel, but multiplication by p collapses it. No prime above (33R(R+1)/2) can fill by cardinality. The exact least positive scaling factors *of the divided-by-10 templates* for R=2,3,4 are respectively
```
74364290
364998899478142930
3006734483307352379739278010890.
```
They already include 2 and 5, so one divides them by 10 to get the additional multiplier of the original physical templates. At R=2 both constant double words pass at 17 when tested separately, but their union fills. At R=3, pooling the constant words still covers only 57 residues at each of 59 and 61; the mixed words fill both wheels.

## A finite integer-address test gives the eventual slope

For a nonnegative integer n let f(n) be one plus the least a+b in a representation (n=s+504a+1032b), (s\in S), taking infinity when there is none. To evaluate it at a particular s, set (v=(n-s)/24) if this is a nonnegative integer. Solve (21a+43b=v). The least possible a is
```
a0 = −2v mod 43,  with 0≤a0≤42.
```
If (21a_0\le v), this choice minimizes a+b; otherwise no representation exists for that s. Take the minimum across S. This tracks the number of full moves as well as absolute offset.

The set S represents exactly the twelve classes modulo 24 whose reductions mod 6 belong to (E=\{0,3,5\}). Since (s\le1032), for (n\ge B=22200=1032+504\cdot42) this is the precise finiteness test for f, and
```
n/1032 ≤ f(n) ≤ n/1032+23,     f(n+1032)=f(n)+1     (when finite).
```
The lower estimate counts the final prefix as at most one whole move. The upper follows from (1+a+b=1+(n-s+528a_0)/1032).

Now choose any p>100000 coprime to 6. For each x mod p, in ([0,p-1]), lift it to the first nonnegative (n=x+lp) for which f is finite. This first viable lift has the fewest moves: once n≥B, the next lift's lower estimate beats its upper estimate, and if n<B then (f(n)\le1+n/504<p/1032). In the sequence of classes mod 6 with step p, at most two consecutive classes lie outside E. Thus if (x\ge B), then (l\le2), and if (x<B), then (l\le3).

Some x in the final six positions have (l=2), so the maximum is at least ((3p-6)/1032). For p>100000 it is larger than every contribution from (x\ge B,l\le1) or (x<B,l\le2). For the remaining large x one can move up by 1032 until x is within the last 1032 positions; this retains (l=2) and increases f by one. Therefore the **exact** horizon is the maximum of:
1. (f(3p-j)) for (1\le j\le1032) with (p-j) and (2p-j) both outside E mod 6;
2. (f(3p+x)) for (0\le x<B) with (f(x)=\infty), (x+p,x+2p) outside E, and (x+3p) in E mod 6.

Increasing p by 1032 keeps every test and adds three to every retained f. This proves the stated eventual formula. Consequently, writing (artheta(X)=\sum_{p\le X}\log p), the least scale has log (artheta(344R)+O(\log R)): the decision differs from the simple cutoff only in a fixed-width interval of wheel primes, apart from finitely many small wheels. For example (h(100003)=313) and (h(100019)=317), verified both ways.

The [Project 04 two-generator padding](https://github.com/eliottcassidy2000/absolute-shtuka/blob/af7ddd3b4590d939e0fbf391878801dd1a109ce5/sources/project04-sharp-two-generator-padding.md) suggested keeping the least residue representative, but a wheel also needs the least number of generators, not just attainment. The [Bernoulli carry graph](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/05-knowledge/results/forest_20260926_bernoulli.md) suggested separating initial missing addresses from the tail; the [toothpick extension graph](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/05-knowledge/results/toothpick_grammar_creators_20261116/TOOTHPICK.md) suggested pricing the union of branches instead of a single representative. These are transfer ideas, not proof inputs.

```js
function Rcode(P,d,p){let D=new Int32Array(p);D.fill(-1);let q=new Int32Array(p),n=0;const mod=x=>((x%p)+p)%p;
for(let z of P){let x=mod(z);if(D[x]<0){D[x]=0;q[n++]=x;}}
for(let i=0;i<n;i++)for(let a of d){let y=mod(q[i]+a);if(D[y]<0){D[y]=D[q[i]]+1;q[n++]=y;}}
return n===p?D[q[n-1]]+1:Infinity;}
const tape=(t,a)=>Array.from({length:24},(_,i)=>i<8?(i%2?1:5):i<16?21:t==="A"&&i%2?1:1+4*a);
const off=g=>g.reduce((a,v)=>a.concat(a.at(-1)+v),[0]);
const A=off(tape("A",19)),F=off(tape("F",26)),D=[A.at(-1),F.at(-1)];
const wt=(p,i)=>Rcode(i===0?[...A,...F]:i===1?A:F,i===0?D:i===1?[D[0]]:[D[1]],p);
const pr=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const E=new Set([...A,...F].map(x=>x%6)),S=[...new Set([...A,...F])],B=22200;
const mod=(z,m)=>((z%m)+m)%m;
function h(N){let v=Infinity;for(let s of S)if(N>=s&&(N-s)%24===0){let k=(N-s)/24,a=mod(-2*k,43);if(21*a<=k)v=Math.min(v,1+a+(k-21*a)/43);}return v;}
function form(p){
 let H=0,W=[];
 const w=(x,n)=>{const y=h(n);if(y>H){H=y;W=[];}if(y===H)W.push([x,n]);};
 for(let j=1;j<=1032;j++){let x=p-j;if(!E.has(x%6)&&!E.has((x+p)%6))w(x,x+2*p);}
 for(let x=0;x<B;x++)if(h(x)===Infinity&&!E.has((x+p)%6)&&!E.has((x+2*p)%6)&&E.has((x+3*p)%6))w(x,x+3*p);
 return [H,W];
}

for(const p of [100003,100019,100043,100049,101003])if(form(p)[0]!==wt(p,0)||form(p+1032)[0]!==form(p)[0]+3)throw Error("large wheel");
const expected=[
["2,5,7,11,13,17,19,23","74364290"],
["2,5,7,11,13,17,19,23,29,31,37,41,59,61","364998899478142930"],
["2,5,7,11,13,17,19,23,29,31,37,41,47,53,59,61,67,71,73,89,107","3006734483307352379739278010890"]];
for(let R=2;R<=4;R++){
 const p=Array.from({length:33*R*(R+1)/2},(_,i)=>i+1).filter(p=>pr(p)&&wt(p,0)<=R);
 if(p.join()!==expected[R-2][0]||String(p.reduce((a,b)=>a*BigInt(b),1n))!==expected[R-2][1])throw Error("scale");
}

```
