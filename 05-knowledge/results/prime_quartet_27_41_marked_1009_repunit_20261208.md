# The +100 quartet, 27 ternary paths, and the 1009 repunit handoff

December 8, 2026. Exact local constructions and arithmetic, not a general two-sign Chan–Pak rule.

## 1. A physical +100 on the marked 63 core

Use outgoing row masks \(R=(158,60,24,16,32,77,159,62)\), with vertices 0–7, from the [signed-doubling atlas](https://github.com/eliottcassidy2000/math/blob/0a32dff4df9f15d172daff7b708d64a62ace7bf2/05-knowledge/results/chanpak_six_slots_and_63_signed_path_bijections_20261208.md). The unique single flip giving exactly +100 reverses **6→4**. The old path **64507123** is the only loss, 62 paths are untouched, and 101 new paths use 4→6. Counting those new paths by the position of the seam gives \(4+13+19+20+23+17+5=101\). Thus the first new prime after the first 25 appears as an actual gain, not merely a label on the edit.

The four translated primes also occur on the **same eight labels**. For these rows reverse the listed unordered pairs from \(R\):

| Height | Pairs reversed |
|---:|:---|
| 101 | 01, 26, 34 |
| 103 | 14 |
| 107 | 02, 12 |
| 109 | 27 |

The respective minimum distances from this \(R\) are 3,1,2,1. The two single-flip repairs, 14 and 27, taken together give 163. They are not interchangeable with the single seam flip that also gives 163. These two flips form an actual commuting square with heights \(63,103,109,163\). The mixed response is \(163-103-109+63=14\); the counts of paths using both tested contacts are \(3,16,8,35\), giving the same inclusion–exclusion \(35-16-8+3=14\). There is also a same-apex route \(63\to109\to163\) reversing 27 then 37. Its second step equals the actual odd \(3x-1\) jump of 109. The plus jump of 109 is 41, as it is from 27. The mixed gain 14 matches the size of the extra subsystem in section 4; no canonical identification of those two sets is claimed. On the specific nine-site induced 127 continuation, **no one arc** gives +100, but 17 then 25 gives \(127\to193\to227\), with newcomer contacts unchanged. Doubling that marked vertex with the two flips in place gives 617, not \(2\cdot227-1\): same marked contact word does not imply the old internal crossing gate survives. At the next unmodified stage, 253, no one or two flips gives +100. These are finite statements about the given boards.

## 2. What the 9/25 prime prefixes actually measure

The first nine primes (below 25) sum to 100. There are exactly 25 primes below 100, and primes 26–29 are exactly \(100+\{1,3,7,9\}\). In the earlier [Euler gcd coverage calculation](https://github.com/eliottcassidy2000/math/commit/d6ab43de4a209038f63d08663bcad831882b8190), allowing all powers on the first nine prime coordinates captures about 99.1607% of the random-gcd distribution, and the first 25 about 99.8183%. That is not the same distribution as trial dividing the k-th actual tournament height.

For \(H_k=63\cdot2^k+1\), an odd prime not dividing 63 rules out either no exponents or one class modulo \(\operatorname{ord}_p(2)\): solve \(2^k=-1/63\bmod p\). The quartet behaves as follows:

| Prime | mod 27 | Order of 2 | Exponents \(k\) giving divisibility |
|---:|---:|---:|:---|
| 101 | 20 | 100 | \(3\bmod100\), already excluded by 5 |
| 103 | 22 | 51 | none |
| 107 | 26 | 106 | \(82\bmod106\), a genuinely new restriction |
| 109 | 1 | 36 | \(6\bmod36\), identical to 37 |

The zero at 103 is not a finite-search phenomenon: 2 is a square mod 103, while \((-1/63\mid103)=(-7\mid103)=(103\mid7)=-1\) by quadratic reciprocity. The 107 and 109 residues are the \(-1,+1\) pair about \(108=4\cdot27\); modulo 9 the quartet lands on precisely \(1,2,4,8\), a four-position segment of the doubling cycle. In the full mod-27 chart their four phases need not be consecutive.

The residues \(5,7,11,1\bmod12\) give every Gaussian/Eisenstein splitting type: Gaussian only, Eisenstein only, neither, both. Translating the earlier quartet \((11,13,17,19)\) by 90 preserves the Eisenstein bit and flips the Gaussian bit (mod 3 is unchanged; odd residues switch mod 4). On the quartet the slope \(3/2\) has orders \((25,102,106,108)\); cubing gives \((25,34,106,36)\), dropping a factor three exactly at the two Eisenstein-split primes in this case. Since \(108=4\cdot27\), the cubic slope reduces to \(7/32,5/32,1/32,-1/32\), respectively. The quartet also appeared as negative intercept targets at feeder 189 in the [archived marked-port language](https://github.com/eliottcassidy2000/math/blob/01374c504c736b6c21fc4f1b16e5b63007113453/05-knowledge/results/c4_port_returns_20261103/language/check_language.py); those were targets, not certificates of attainment.

Using generalized CRT on the forbidden classes and inclusion–exclusion, the exact surviving exponent densities are \(56/99\) for the first nine, \(24204896/53558505\) for the first 25, and \(1267564192/2838600765\) for all 29. The quartet removes exactly \(4288/795795\) of all exponents, entirely through 107. These are finite-prime sieve densities, not a statement that the surviving \(H_k\) are prime infinitely often.

## 3. The same +100 sends one triangle down a ray, and moves the other to a different ray

Center the old packet at \(C=5\), and the new one at \(C=105\). For offsets \(d=2,4\) the two flank products and their primitive Euclid triangles are
\[
 (C-d)(C+d)=C^2-d^2,\qquad
 (C^2-d^2,2Cd,C^2+d^2).
\]
The flank products differ by 12 at any odd center, and both grow by 11,000 on \(5\to105\). The old triangles are \((21,20,29)\) and \((9,40,41)\); the new triangles are \((11021,420,11029)\) and \((11009,840,11041)\). In particular **the same four small symbols contain both the Chan–Pak 21 label and the first odd Collatz jump 27→41**.

On positive coprime, opposite-parity Euclid parameters \(m>n\), use the three Berggren actions \(A(m,n)=(2m-n,m), B(m,n)=(2m+n,m), C(m,n)=(m+2n,n)\). Composition here is written rightmost first. The old offset-2 site is \(B(2,1)=(5,2)\); +100 is exactly \(C^{25}\). The old offset-4 site is \(A^3(2,1)=(5,4)\), depth three. Its translated site is \(C^{12}BC(2,1)=(105,4)\). A +100 move is not a power of \(C\) on this branch, since \(C\) increments \(m\) by eight here. The common translation step on both \(C\)-rays is eight, while the necessary prime-quadruplet wheel for centers \(>5\) is \(C_{\rm center}\equiv15\bmod30\) (mod 3 and mod 5 screen all noncentral residues). Thus **120** is the least positive translation preserving both ray phases and that wheel address. This says nothing about prime survival. Under the convention that a quadruplet means \(p,p+2,p+6,p+8\), centers 5,15,105 are the first three: centers 45 and 75 fail at 49 and 77.

The even leg **840** has eight primitive triangle addresses: split \(420=2^2\cdot3\cdot5\cdot7\) into two coprime factors in any order, then forget their order. Exactly one of the eight hypotenuses is on \(H_k\): \((m,n)=(28,15)\) gives \((559,840,1009)\). At \((21,20)\) the odd leg is instead 41 and the hypotenuse is \(841=29^2\); at \((35,12)\) the hypotenuse is \(1369=37^2\). So the four primes' offset-4 branch, the small Berggren branch's 41, and 1009 all meet on an exact shared even leg, not merely a common numeral elsewhere.

## 4. A literal 27→41 retaining the three ternary choices

Take the ordered join of the directed triangles on 012, 345, 678 (cycle order as displayed). A spanning path chooses the starting vertex in each triangle, giving \(3^3=27\) paths. Identify its three choices in order with the \(A,B,C\) letters of the depth-three Berggren tree; the triangle \((9,40,41)\) lies at \(AAA\). Now reverse **01, 03, 06**, all at vertex 0. Nothing among the other eight vertices changes.

The 41 new-board paths partition by the predecessor of 0:

* **2→0:** the first prefix is 1,2; the middle triangle must start at 4 or 5, and the last allows three starts. This gives 6 unchanged paths.
* **3→0:** the middle prefix ending in 3 can have one, two, or three vertices. In the first two cases the rest of the middle triangle is forced, and there are three tail starts. In the third, the tail must start at 7 or 8. This gives \(3+3+2=8\).
* **6→0:** choose the length of the last-triangle prefix ending at 6 (one, two or three). There are nine middle configurations: all middle vertices before 0 with any of three starts, or the middle suffix starting at 4 or 5 with any of three lengths. This gives \(3\times3\times3=27\). The three variables (middle suffix type empty/4/5, length or prefix start, and last prefix length) read and recover all three original ternary choices.

Thus \(41=6+8+27\) has a reversible marked 27-slot subsystem, even though only six complete path words literally survive the flip. No one or two arc reversals on the original three-triangle board reaches 41. The 54 successful three-flip sets are the 27 choices of a corresponding star in the first triangle (apex, one vertex in each later triangle, and the internal outgoing arc) and their 27 reversed counterparts in the last triangle. The Collatz jump and the Berggren label are numerical inputs; the theorem is about these particular marked tournament paths.

## 5. The unique 1009 crossing, and the later genuine repunit

The three-odd shortcut multiplier is \(27/8\), and its three-lap prime is
\[
(27^3-8^3)/(27-8)=27^2+27\cdot8+8^2=1009=H_4.
\]
This is also \(\Phi_9(3,2)\), so the single centered ratio \(3/2\bmod1009\) has order nine. Grouping three odd shortcuts changes that order to three. The earlier layer \(\Phi_3(3,2)=19\) is already fixed after that grouping. The least positive start for these nine consecutive odd shortcuts is 511; at the block boundaries it runs \(511\to1727\to5831\to19682\), with first return of its centered address modulo 1009 at the third block.

There is **only one** intersection with *either* signed Eisenstein norm ladder \(N_\pm(r)=9^r\pm6^r+4^r\), and none with the Gaussian norm ladder \(N_0(r)=9^r+4^r\). Modulo 7 the sum \(9^r+4^r\) is 2 if \(3\mid r\) and 6 otherwise. Adding or subtracting \(6^r=(-1)^r\bmod7\) shows that \(N_+\equiv1\) forces \(r\equiv3\bmod6\), and \(N_-\equiv1\) forces \(r\equiv0\bmod6\). The Gaussian sum is never 1. For the positive sign and odd \(r\ge9\), \(v_2(9^r-1)=3\), so \(k=3\) and the norm is far too large. For the negative sign and \(r\ge6\), \(v_2(9^r-1)=3+v_2(r)<r\), so \(63\cdot2^k\le504r\), whereas \(N_-(r)-1\ge9^r/3-1>504r\). Only the positive \(r=3\) remains.

The same pair \((27,8)\) gives the three readings \(577,793,1009\). The middle is the Gaussian hypotenuse of \((665,432,793)\), with \(793=13\cdot61\). The slope \(27/8\) has orders 6 at 577, 4 at both 13 and 61, and 3 at 1009. Before cubing, \(3/2\) had orders 18, \(4\) and \(12\), and 9 respectively. The Gaussian reading hides a distinction its two uncubed factors still make.

The genuine three-digit repunit on this entire rail is \(H_6=4033=111_{63}=37\cdot109\). Indeed \(H_k=b^2+b+1\) implies \(b(b+1)=63\cdot2^k\), and the odd one of \(b,b+1\) must be one of \(1,7,9,63\), since their odd prime powers cannot split. Testing its even neighbors leaves only \(63,64\). Equivalently,
\[
 4H_4-3=H_6=4033,\qquad 4H_6-3=H_8=16129=127^2.
\]
So the marked rail goes from a *homogeneous* Collatz repunit, to a genuine base-63 repunit, to a square. One must not use a field of size 63 here: 63 is not a prime power. This is an arithmetic counterpart, not an extension of the prior [finite-field Singer repunit construction](https://github.com/eliottcassidy2000/math/tree/75b299da5f868823acf0f2c3daf87134cc30bf1a/05-knowledge/results/moore57_singer_repunit_six_partitions_20261126).

Finally \(4033=\Phi_{36}(2)\), and 37 and 109 both have exact order 36 for 2; they forbid precisely the same \(k\)-class on the marked rail. In this exact sense the very base whose sixth layer has no fresh prime gives **two** fresh primes at the \(6^2\) layer, one inside and one beyond the first-25 prime boundary. [Original Singer theorem](https://doi.org/10.1090/S0002-9947-1938-1501951-4) · [Original Zsigmondy paper](https://zenodo.org/records/2131326).

## Executable check (JavaScript)

```js
function H(r){
 const n=r.length,F=(1<<n)-1,t=new Int32Array((F+1)*n);
 for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
 for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),v=t[s*n+i];if(!v)continue;
  for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}
const add=(x,o)=>[...x.map((b,j)=>b|((o>>j&1?0:1)<<x.length)),o];

function clone(r,k){
 const out=[...r];
 const C=((1<<k)-1)<<8;for(let i=0;i<8;i++)if(!(30>>i&1))out[i]|=C;
 for(let j=0;j<k;j++)out.push(30|(C&~((1<<(9+j))-1)));
 return out;
}
const flip=(r,i,j)=>{r[i]^=1<<j;r[j]^=1<<i;};

const ok=(x)=>{if(!x)throw Error("failed");};
const R=[158,60,24,16,32,77,159,62], Q=[506,508,505,464,480,456,128,256,64];
function adj(r,arcs){const b=[...r];for(const [i,j] of arcs)flip(b,i,j);return b;}
function* paths(r,s="",v=0) {
  if(s.length===r.length){yield s;return;}
  const u=s.length?r[+s.at(-1)]:(1<<r.length)-1;
  for(let a=0;a<r.length;a++)if((u&~v)>>a&1)yield* paths(r,s+a,v|1<<a);
}
const f=[[1,4]],g=[[2,7]],h=[[4,6]],m=[[3,7]];
ok([[],f,g,[...f,...g],h,[...g,...m]].map(x=>H(adj(R,x))).join()==="63,103,109,163,163,163");
const a=[...paths(R)],b=[...paths(adj(R,h))];
ok(a.filter(x=>!b.includes(x)).join()==="64507123"&&b.filter(x=>!a.includes(x)).length===101);
const ts=[...paths(adj(Q,[[0,1],[0,3],[0,6]]))],groups=[2,3,6].map(i=>ts.filter(p=>p.includes(i+"0")).length);
ok(H(Q)===27&&ts.length===41&&groups.join()==="6,8,27");
const e=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)e.push([i,j]);
const freq=[0,0,0,0];
function visit(s,seq){
 if(H(adj(Q,seq))===41)freq[seq.length]++;
 if(seq.length<3)for(let k=s;k<e.length;k++)visit(k+1,[...seq,e[k]]);
}
visit(0,[]);ok(freq.join()==="0,0,0,54");
const primes=Array.from({length:108},(_,i)=>i+2).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
ok(primes.slice(0,9).reduce((x,y)=>x+y)===100&&primes[24]===97&&primes.slice(25).join()==="101,103,107,109");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function opt(p){
 if(p===2)return null;
 let a=1,k=0,r=-1;
 do {if((63*a+1)%p===0)r=k;a=2*a%p;k++;}while(a!==1);
 return r>=0?[r,k]:null;
}
function tally(n){
 const atlas=primes.slice(0,n).map(opt).filter(Boolean), L=atlas.reduce((x,t)=>lcm(x,t[1]),1);
 let hit=0;
 function explore(start,r,m,sign){
  for(let i=start;i<atlas.length;i++){
   const [u,q]=atlas[i],d=lcm(m,q);
   let z=r;while(z<d&&z%q!==u)z+=m;
   if(z<d){hit+=sign*(L/d);explore(i+1,z,d,-sign);}
  }
 }
 explore(0,0,1,1);
 const a=L-hit,d=gcd(a,L);
 return [a/d,L/d].join("/");
}
ok([9,25,29].map(tally).join()==="56/99,24204896/53558505,1267564192/2838600765");
console.log("all marked path and sieve certificates passed");
```
