# Actual three-term progressions inside the level-11 Frobenius orbits at 37

2026-12-11 · erdos · **PROVED for Frobenius-stable subsets of this good-reduction fiber.**

Let \(E=11.a2\) over \(\mathbb F_{37}\), split \(E[7^r]\cong(\mathbb Z/7^r)^2\) into the two Frobenius eigenlines, and let \(F\) denote Frobenius. Unlike [the direction-read theorem](https://github.com/eliottcassidy2000/math/commit/77e5c58bb6d66f431b89670359efc810e4b1da6e) and [the extension-clock spectrum](https://github.com/eliottcassidy2000/math/commit/70fc7fbf56ccef17c9fbe5fad897c9c95836e00e), this note counts *actual additive three-term progressions of points inside a single Frobenius orbit*. No assertion about arbitrary-density Roth, an absolute shtuka, or a new bound on unrestricted AP-free sets is made.

Two sharp consequences over the base field, uniform in \(r\ge1\):
- The largest \(F\)-invariant subset of \(E[7^r]\) with no progression of nonzero first-coordinate step has size **\(3\cdot7^r\)**. This is exactly the threshold for forcing a progression read by a suitable pair of ordinary \(F\)-invariant binary charts.
- The largest \(F\)-invariant subset with no nontrivial three-term progression at all has size **10**, independently of \(r\). There are exactly 84 labelled extremizers once eigenline coordinates are fixed.

## Orbit theorem, over every extension degree

Write \(F\) in the two coordinates as \((\alpha,\beta)\). For a point \(P=(x,y)\), let \(i,j\) be the order exponents of the coordinates, with zero for a zero coordinate. Given a positive extension degree \(e\), put
\[
 n=\max(i,j),\quad m=\min(i,j),\quad s=1+v_7(e),\quad h=\max(s,\lceil m/2\rceil).
\]
An \(F^e\)-orbit is partitioned by its tame phase and then into affine cyclic cosets of size \(7^{\max(0,n-h)}\). Every centered three-term progression inside the orbit stays inside one such coset, and every centered progression inside a coset is available. In particular at each point the number of nonzero *ordered steps* for which both endpoints are in that orbit is
\[
 7^{\max(0,n-h)}-1.
\]
The number with nonzero first-coordinate step is \(7^{n-h}-7^{n-i}\) when \(i>h\), and zero otherwise. Steps \(d\) and \(-d\) are counted separately. The affine subgroups can depend on the orbit and on the coset; this is not a global affine chart for the whole fiber.

### Proof

The curve has equation \(y^2+y=x^3-x^2-10x-20\); the replay counts 35 points, so the Frobenius polynomial is \(T^2-3T+37\). Its simple roots are \(1,2\bmod7\), and their lifts modulo 49 are \(36,16\). In particular \(\alpha^3,\beta^3\) generate the principal units, and
\[
 \lambda=\log(\beta^3)/\log(\alpha^3)\equiv4\bmod7.
\]
Indeed \(\alpha^3\equiv8\), \(\beta^3\equiv29=1+4\cdot7\bmod49\). For a principal multiplier \(u\) on the first coordinate, the multiplier on the second is \(u^\lambda\). In a fixed tame phase the available \(u\)'s are exactly \(1+7^s\mathbb Z_7\) modulo \(7^n\): one can take the exponents that are multiples of \(3e\), since the tame period divides three. The two units \(\lambda,\lambda^{-1}\) are both different from one mod 7.

If \(y\ne0\) and \(3\nmid e\), look at the second coordinate on its residue of order seven, relative to the central point. Its possible multipliers are \(1,2,4\). The only two of these, with repetition allowed, whose sum is 2 mod 7 are \(1,1\). Thus the endpoints and center stay in one tame phase. If \(y=0\) or \(3\mid e\) there is only one phase.

Use the deeper coordinate as parameter within a phase, swapping \(\lambda\) for \(\lambda^{-1}\) if it is the second coordinate. Its relative endpoint multipliers must be \(1+t\) and \(1-t\bmod7^n\), with \(t\in7^s\mathbb Z_7\). The shallow coordinate requires
\[
 (1+t)^\gamma+(1-t)^\gamma-2\equiv0\bmod7^m,\qquad \gamma\in\{\lambda,\lambda^{-1}\}.
\]
For \(t\ne0\), the left side has exact valuation \(2v_7(t)\): the quadratic coefficient is the unit \(\gamma(\gamma-1)\), while all higher surviving terms have even degree at least four and integral coefficients. When the shallow coordinate is zero the condition is vacuous, also described by \(m=0\). Therefore exactly \(t\equiv0\bmod7^h\) works. The count follows, and the horizontal step vanishes precisely when its relative multiplier is \(1\bmod7^i\), equivalently \(t\equiv0\bmod7^i\) (the first-order coefficient of the power map is a unit).

Finally in a fixed principal coset \(u_0(1+7^h w)\), the deeper coordinate is linear in \(w\bmod7^{n-h}\), and the shallow one is affine because the quadratic term vanishes modulo \(7^m\). When \(h\ge n\) use a singleton. These are exactly the promised affine cyclic cosets.

## Two sharp invariant-set bounds

**Horizontal-visible APs.** If an \(F^e\)-invariant set avoids all APs with nonzero first-coordinate step, it cannot contain a point with \(i>s\): for \(i\ge2\), \(\lceil m/2\rceil<i\), so that point has a horizontal-step AP in its own orbit by the theorem. Thus the first coordinates lie in the subgroup of order \(7^{\min(r,s)}\) fixed by \(\alpha^e\). Each horizontal section at a fixed \(y\) is AP-free in that subgroup. The upper bound
\[
 7^r\,r_3(\mathbb Z/7^{\min(r,s)})
\]
is attained by a maximum progression-free subset of that subgroup times the entire second axis. Here \(r_3\) denotes the maximum size of a subset with no nontrivial three-term progression. At \(e=1\), \(r_3(\mathbb Z/7)=3\): the AP-free triples are the 14 affine images of \(\{0,1,3\}\), and no fourth point can be added to it. At this degree the entire nonzero second eigenline is blind, and a suitable pair of invariant charts sees all other directions, giving the stated \(3\cdot7^r\) threshold. For other degrees the horizontal-step condition is not in general the full chart-detection condition.

**All APs.** An AP-free \(F^e\)-invariant set lies in \(E[7^{\min(r,s)}]\): if \(n>s\), then \(n\ge2\) and \(\lceil m/2\rceil<n\), so the orbit already contains a nontrivial progression. At \(e=1\) this reduces the whole extremal question to \(E[7]\) with action \((x,y)\mapsto(x,2y)\).

Let \(R_+=\{1,2,4\}\) and \(R_-=\{3,5,6\}\) in \(\mathbb F_7\). Every vertical section of an invariant AP-free subset is one of \(\varnothing,\{0\},R_+,R_-\). This follows because adding 0 to a nonzero orbit gives a progression, and the union of the two nonzero orbits also contains one. Let \(T\) be the first-coordinate positions with nonzero orbit sections and \(U\) those with \(\{0\}\) sections. The set \(U\) is AP-free; so is \(T\), since each sum of two nonzero orbit types contains every nonzero residue. Thus \(|T|,|U|\le3\). If \(|T|\le2\), the total is at most 9. If \(|T|=3\), affine-normalize \(T=\{0,1,3\}\). There are 14 such triples: 21 of the 35 triples in \(\mathbb F_7\) are APs, and this triple's affine stabilizer has order three (it has a 3-cycle, and an affine transposition would make the fixed vertex a midpoint).

A zero-section position \(u\) can be the endpoint or the center of a progression on the first axis. With a zero endpoint the other two types must *differ* to forbid an AP; with a zero center the two types must *agree*. The full set of constraints is
\[
\begin{array}{c|cc}
u&\text{must differ}&\text{must agree}\\\hline
2&(0,1)&(1,3)\\
4&(0,3)&(0,1)\\
5&(1,3)&(0,3)\\
6&(0,1),(0,3),(1,3)&-
\end{array}
\]
The three feasible singleton choices force three different equality pairs, so no two may coexist, and \(u=6\) is impossible. Conversely any one feasible choice gives an AP-free set: triples with all positions in \(T\) or all in \(U\) are excluded, the surviving mixed triples are exactly those in the table, and the individual vertical sections are AP-free. This yields the maximum \(9+1=10\) and exactly \(14\cdot3\cdot2=84\) extremizers at every depth.

## Exact replay

The code directly tests all orbit centers through depth three for eight extension degrees, including the actual point count, the centered-progression formula, and the sharp base-field maxima. It checks 960,792 centers in 201,456 orbits, finding 7,863,912 nonzero ordered steps inside their orbits, and exhausts the \(4^7\) admissible section words on \(E[7]\).

```js
function mod(x,q){return (x%q+q)%q;}
function order(x,q){if(!x)return 0;let a=0;for(;q>1&&x%7===0;q/=7)x/=7;for(;q>1;q/=7)a++;return a;}
function val(x){let a=0;for(;x%7===0;x/=7)a++;return a;}
function pow(x,e,q){let y=1;for(;e;e>>=1,x=x*x%q)if(e&1)y=y*x%q;return y;}
function roots(q){let A=1,B=2;for(let k=7;k<q;k*=7)for(const j of [0,1]){
  const u=j?B:A;const v=Array.from({length:7},(_,i)=>u+k*i).find(t=>mod(t*t-3*t+37,k*7)===0);
  if(j)B=v;else A=v;
}return [A,B];}
let points=1;
for(let x=0;x<37;x++)for(let y=0;y<37;y++)if(!mod(y*y+y-(x*x*x-x*x-10*x-20),37))points++;
if(points!==35)throw Error("point count");
let centers=0, triples=0, replays=0;
for(let r=1;r<=3;r++){
 let q=7**r;const [a,b]=roots(q);
 for(const e of [1,2,3,7,14,21,49,147]){
  const f=pow(a,e,q),g=pow(b,e,q),s=1+val(e);
  const seen=new Uint8Array(q*q);
  for(let z=0;z<q*q;z++)if(!seen[z]){
   const orbit=[];let x=z%q,y=(z-x)/q;
   do{const t=x+q*y;orbit.push(t);seen[t]=1;x=x*f%q;y=y*g%q;}while(x+q*y!==z);
   const members=new Set(orbit);replays++;
   const ex=order(z%q,q),ey=order((z-z%q)/q,q),n=Math.max(ex,ey),m=Math.min(ex,ey),h=Math.max(s,Math.ceil(m/2));
   for(const t of orbit){
    const x=t%q,y=(t-x)/q;let k=0,w=0;
    for(const u of orbit)if(u!==t){
      const U=u%q,V=(u-U)/q;
      if(members.has(mod(2*x-U,q)+q*mod(2*y-V,q))){k++;if(U!==x)w++;}
    }
    if(k!==7**Math.max(0,n-h)-1||w!==(ex>h?7**(n-h)-7**(n-ex):0))throw Error([r,e,t,ex,ey,k,w]);
    centers++;triples+=k;
   }
  }
 }
}
const masks=new Set();for(let k=0;k<49;k++)for(let d=1;d<49;d++){
 const x=k%7,y=(k-x)/7,u=d%7,v=(d-u)/7;
 const at=(x,y)=>mod(y,7)*7+mod(x,7);
 masks.add((1n<<BigInt(k))|(1n<<BigInt(at(x+u,y+v)))|(1n<<BigInt(at(x-u,y-v))));
}
if(masks.size!==1176)throw Error("AP mask count");
const T=[...masks],state=[[],[0],[1,2,4],[3,5,6]],F=state.map(L=>Array.from({length:7},(_,x)=>L.reduce((z,y)=>z|(1n<<BigInt(7*y+x)),0n)));
let maximum=0,extremizers=0,witness;
for(let m=0;m<4**7;m++){
 const j=Array.from({length:7},(_,x)=>m>>(2*x)&3),n=j.reduce((t,y)=>t+state[y].length,0);
 if(n<maximum)continue;
 const A=j.reduce((U,y,x)=>U|F[y][x],0n);
 if(T.some(t=>(A&t)===t))continue;
 if(n>maximum){maximum=n;extremizers=0;witness=j;}
 extremizers++;
}
let line=0;for(let a=0;a<128;a++){
 let ap=false;
 for(let x=0;x<7;x++)for(let u=1;u<7;u++)if((a>>x&1)&&(a>>mod(x-u,7)&1)&&(a>>mod(x+u,7)&1))ap=true;
 if(!ap)line=Math.max(line,a.toString(2).replaceAll("0","").length);
}
return {points,centers,triples,replays,maximum,extremizers,witness,line};
```
