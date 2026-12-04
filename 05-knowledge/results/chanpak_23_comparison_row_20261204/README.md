# One new comparison row over the 23-path seed

This applies the golden quintic's “change one coefficient, keep the rest fixed” idea to real tournament deformations. The useful analogue is a whole new comparison row, not a fixed number of reversed arcs. **Finite theorem:** every prime \(23\le p\le 3,000,000\) and its septuple \(7p\) can be realized from the 23-path fiber, with arbitrary exterior transitive padding and at most two vertex additions or a single arc reversal. No assertion for all primes. The prime and septuple lanes are the separate atoms in the [Chan–Pak reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md); see also [Chan–Pak's original conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

## The complete one-row equation

Take any of the four six-site cores \(D\) of height 23 (the least-mask codes 24, 28, 81, 147 in the [all-order census](../h23_three_tournament_moves_20261130/EXTENSIONS.md)). Put transitive flanks before and after it in the dominance order and add \(v\). On the left, read the binary digits of \(x\) as the wins of \(v\), most significant first. On the right, read the reverse complement of the digits of \(y\) as the wins of \(v\). The empty word is 0. Redundant leading zeros on the left or trailing ones on the right are exterior singleton components and may be removed; the two integer addresses represent every comparison row to the padded seed.

For a fixed core and a mask \(Q\) of sites beating the new vertex, write \(h=H(D)\), \(K=H(D+v)\). Let \(E(S)\) count the paths on \(S\subset D\) ending in \(Q\), and \(S_0(S)\) those starting in \(D\setminus Q\), both zero on the empty set. Set
\[
\begin{split}
Z&=\sum_{S} H(D[S])H(D[D\setminus S]),\\
L&=\sum_{S} E(S)H(D[D\setminus S]),\\
R&=\sum_{S} H(D[S])S_0(D\setminus S),\\
a&=h-S_0(D),\qquad b=h-E(D).
\end{split}
\]
With \(F(0)=0,\ F(2u)=F(u)+u+[u\ {\rm odd}],\ F(2u+1)=F(u)\), the exact count for **all nonnegative** addresses is
\[
 H(x,y)=K+Zxy+Lx+Ry+h(F(x)+F(y))+a[x\ {\rm odd}]+b[y\ {\rm odd}]. \tag{1}
\]

To see the parity corrections, cut a spanning path at \(v\). In any transitive flank, the portion before \(v\) and the portion after \(v\) are each increasing. A split is usable on a nonempty pre-half if its last site beats \(v\), and on a nonempty post-half if its first site loses to \(v\). The number of usable nonempty left post-halves is \(x\), and the number of usable nonempty right pre-halves is \(y\), by the binary weights on the first or last chosen site. If both halves of a single flank are nonempty and usable, the count is \(F(z)+[z\ {\rm odd}]-1\) for its positive address \(z\). Indeed a post first site \(i\) before a pre last site \(j\) contributes \(2^{j-i-1}\), and the additional case \(i=j+1\) adds the count of adjacent \(01\)'s instead of \(10\)'s. Their difference is last bit minus first bit, which is \([z\ {\rm odd}]-1\) on either flank. Allowing the compatible empty half restores \(+1\), and the resulting term \(F(z)+[z\ {\rm odd}]\) holds even for the empty word. If both the right pre-half and the left post-half are empty, all mixed contributions reduce to the core cut, except that an odd left word rejects paths starting at \(v\) in the core, and an odd right word rejects paths ending there. These losses are \(S_0(D)\) and \(E(D)\) respectively, which gives (1). This extends the prior two-flank equation on even addresses.

**An exact inverse rather than just a residue condition.** All the displayed coefficients are nonnegative and \(F(y)\le y\) by its digit recurrence (induct on \(y-F(y)\ge[y\ {\rm odd}]\)). When \(xy>0\), one side is at most \(\sqrt{N/Z}\) at a target \(N\). Fix that side, exchanging the left/right coefficients when necessary. The remaining equation has the form \(Ay+hF(y)+b[y\ {\rm odd}]=N'\), \(A>0\). Removing the low bit replaces \((A,b,N')\) by
\[
 (2A+h,h,N')\quad\text{or}\quad(2A,0,N'-A-b)
\]
on the even or odd branch, respectively. When \(A\ge \sqrt{hN}+h\), \(0\le F(y)\le y\) bounds the trial interval between \((N'-b)/(A+h)\) and \(N'/A\) to length less than two. Before that, the branching tree has \(O(1+\sqrt N/A_{\rm initial})\) nodes for a fixed profile. Since \(A_{\rm initial}=R+Zx\), trying all short sides yields \(O(\sqrt N(\log N)^2)\) integer arithmetic operations including the exact evaluations of \(F\) at the leaves. Axis cases with zero slope have all heights divisible by 23: the entire core is on one side of the added comparison row and remains an unaltered factor. They cannot supply primes or septuples of primes other than 23. The inverse is a small deterministic search, not a proof that a leaf always matches.

## Finite theorem and replay

The four cores and all masks give 248 distinct six-coefficient profiles. Use (1) with the positive-term bounds \(K+Lx+Ry+Zxy\le N\) to scan each profile. At target cap \(3,000,000\) scan heights through \(21,000,000\) to cover both lanes. The profile identities were checked against full subset counting at small odd, even and empty addresses.

| Prime cap | Eligible primes \(\ge23\) | Prime witnesses after one addition or unchanged 23 | Septuple witnesses after one addition | Both |
|---:|---:|---:|---:|---:|
| 10,000 | 1,221 | 1,210 | 1,220 | 1,209 |
| 100,000 | 9,584 | 9,570 | 9,583 | 9,569 |
| 1,000,000 | 78,490 | 78,473 | 78,489 | 78,472 |
| 3,000,000 | 216,808 | 216,789 | 216,806 | 216,787 |

The one-addition misses in the prime lane are 
\(29,31,127,373,439,839,1061,4951,5399,5801,8629,11071,11689,69859,209809,421711,658943,1017953,1840847\).
The two misses in the septuple lane are \(7\cdot431\) and \(7\cdot2126303\). One arc reversal supplies 29 and 31 (arc \(\{2,4\}\) on core masks 24 and 81 respectively). Each of the other 19 missing targets has a two-addition construction, all from core 24. The first addition uses just one of five masks \(1,2,3,5,45\), with exterior flanks installed before that step as padding. Then a second comparison row with the address pair in the replay attains the target. For example the first new core has 51 paths with mask 1; using second mask 37 and addresses \((1,9540)\) gives exactly \(14,884,121=7\cdot2,126,303\). The patch certificates are independently checked by splitting the **physical spanning paths** around the second apex; the checker groups flank subsets only by the usability of their two endpoints. No target is admitted based on modular data alone.

## Two limits on turning this into an all-prime proof

**A bounded number of arc changes cannot work.** More quantitatively, for any fixed \(\varepsilon>0\), all but \(o(\pi(X))\) primes up to \(X\) cannot be reached from any padded 23-path tournament by at most \((1-\varepsilon)\log X/\log\log X\) arc reversals. The same holds for their septuples. In the output, there can be only one nonsingleton strong component (for septuples use the already established absence of 7); all other vertices have no effect on the count. Its order is \(O(\log X)\) by [Busch's strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3). On those vertices the initial tournament was transitive except for an induced subset of one of four six-vertex cores, preceded and followed by arbitrary singletons. Up to relabeling it has \(O(n+1)\) possibilities at each order \(n\). There are no hidden choices outside the surviving strong component that change its induced arcs. Thus at most
\[
 O((\log X)^2)\sum_{j\le k}\binom{O((\log X)^2)}{j}
\]
distinct results need be considered. At \(k=\lfloor(1-\varepsilon)\log X/\log\log X\rfloor\) this is \(X^{1-\varepsilon+o(1)}\). By the prime number theorem these cannot cover more than a vanishing fraction. Exterior padding may also be added as sources/sinks during the flip sequence without evading the count, since it can all be installed at the beginning. The argument does not cover adding a new vertex with a freely chosen comparison row, which is exactly why the two kinds of deformation differ here.

**Multiplicative induction followed by a unit edit has a structural break.** If a tournament has at least two nonsingleton strong components, a single flip cannot change its height by \(2\) or \(-2\). For an internal flip the even change is multiplied by the counts of the other components, including an odd factor at least 3. For a cross-component flip \(a\to b\) with \(a\in A,\ b\in B\) and \(A\) before \(B\), each newly allowed spanning word factors into ordered component pieces before and after the new crossing \(b\to a\). Its count is
\[
 P D_A(a)D_B(b)\prod_{A<C<B} Z_C,
\]
where \(P\) is the product of the outside component counts, \(Z_C\) is the all-subset split count, and \(D_A(a),D_B(b)\) are the analogous split counts ending or starting at their crossing mark (on the \(A\) side, the second fragment starts at \(a\); on the \(B\) side, the first ends at \(b\)). Cutting every ordinary Hamiltonian word at the mark gives \(D_A\ge H_A,D_B\ge H_B\); cutting in every position gives \(Z_C\ge(|C|+1)H_C\). If there is an intervening component no old word is lost and the gain is at least twice the old height. If adjacent, the loss is \(P E_A(a)S_B(b)\) for ordinary endpoint path counts. In a strong component every vertex occurs as a possible starting and ending point by rotation of a Hamiltonian cycle. In particular an endpoint misses at least \(|A|-1\) or \(|B|-1\) of its component's paths. With both endpoints in nontrivial components the net gain is at least \(8P\); with just one it is at least \(2P\), and \(P\ge3\) because there is a second nontrivial component outside. Two adjacent singletons just exchange places. This proves the unit-edit obstruction and refines the earlier open-comparison bound. In particular one cannot simply factor a composite predecessor \(p-2\), join its witnesses, and flip an arc to reach \(p\).

## What 23 genuinely brings from group theory

[The ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M23/) identifies the punctured Golay coordinate action by \(M_{23}\) and its \(23{:}11\) subgroup. A 23-cycle in that action is the additive translation on \(\mathbb F_{23}\). Its normalizer in \(S_{23}\) is \(23{:}22\); in the simple group \(M_{23}\) multipliers are restricted to squares by permutation parity. The Sylow count forces the multiplier group to be all eleven squares (a quotient of order one would give \(443520\not\equiv1\bmod23\) Sylow groups). Because \(2^{11}\equiv1\bmod23\), multiplication by 2 generates those multipliers. This is the literal Paley \(23{:}11\) action: translations and square multipliers preserve the quadratic-residue orientation, while nonsquares send it to its converse. Compare the golden \(5{:}4\) normalizer permuting its four phases. The [prior Golay marked charts](../chanpak_h23_golay_chains_20261124/README.md) already exploit coordinates rather than claiming that \(M_{23}\) is an automorphism group of a particular board.

That distinction is forced. Tournament automorphisms act freely on ordered spanning paths, so their order divides the count. A prime path count \(p\ge23\) is necessarily rigid: nontrivial symmetry would require an element of order \(p\), hence a cycle on \(p\) vertices of a nonsingleton strong component. Busch's bound at this order exceeds even \(7p\). The same argument excludes every \(p\)-symmetry in a septuple witness; its automorphism group has order at most seven. In particular full Paley-23 symmetry gives a factor \(23\cdot11=253\), not a 23-path witness. The group can organize candidate edits, but the sought prime-count boards must break that symmetry.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const atoms=[24,28,81,147];
function board(n,code){const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>=1)if(code&1)A[i]|=1<<j;else A[j]|=1<<i;return A;}
function ends(A,reverse=false){
 const n=A.length,M=1<<n,D=Array.from({length:M},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)){
  if(reverse?(A[j]>>i&1):(A[i]>>j&1))D[s|1<<j][j]+=D[s][i];
 }
 return D;
}
const sub=(D,s,mask)=>s?D[s].reduce((a,b,i)=>a+b*(mask>>i&1),0):0;
function records(){
 const out=new Map();
 for(const code of atoms){const A=board(6,code),D=ends(A),S=ends(A,true),h=D.map((x,s)=>s?sub(D,s,63):1);
  assert.equal(h[63],23);
  for(let q=0;q<64;q++){
   let K=0,z=0,L=0,R=0;
   for(let s=0;s<64;s++){const t=s^63,e=sub(D,s,q),b=sub(S,t,q^63);
    K+=(s?e:1)*(t?b:1);z+=h[s]*h[t];L+=e*h[t];R+=h[s]*b;
   }
   const a=23-sub(S,63,q^63),b=23-sub(D,63,q);
   const key=JSON.stringify([K,z,L,R,a,b]);
   if(!out.has(key))out.set(key,{code,q,K,z,L,R,a,b,A});
  }
 }
 return [...out.values()];
}
function direct(rec,x,y){
 const bits=x=>x?Array.from(x.toString(2),Number):[];
 const B=bits(x),C=bits(y).reverse().map(x=>1-x),k=B.length,j=k+6,n=j+C.length,m=n+1;
 const ord=Array(m).fill(0); for(let i=0;i<n;i++)for(let z=i+1;z<n;z++)if(i<k||z>=j)ord[i]|=1<<z;
 for(let i=k;i<j;i++)ord[i]|=rec.A[i-k]<<k;
 for(let i=0;i<n;i++){
  const v=i<k?B[i]:i<j?1-(rec.q>>(i-k)&1):C[i-j];if(v)ord[n]|=1<<i;else ord[i]|=1<<n;
 }
 return sub(ends(ord),2**m-1,2**m-1);
}
function inv(x){let s=0;while(x){let q=Math.floor(x/2);if(!(x%2))s+=q+(q%2);x=q;}return s;}
const profiles=records();
for(const rec of profiles)for(const [x,y] of [[0,0],[1,0],[0,1],[3,0],[0,2],[1,1],[2,3],[3,3]]){
 const {K,z,L,R,a,b}=rec,h=K+z*x*y+L*x+R*y+23*(inv(x)+inv(y))+a*(x%2)+b*(y%2);
 assert.equal(direct(rec,x,y),h);
}

function seven(code,Q){
 const A=board(6,code);return [...A.map((x,i)=>x+((Q>>i&1)<<6)),Q^63];
}
function types(bits){
 const count=new Map();
 for(let s=0;s<2**bits.length;s++){
  let e=2,a=2;
  for(let j=0;j<bits.length;j++)if(s>>j&1)e=1-bits[j];else if(a===2)a=bits[j];
  const k=3*e+a;count.set(k,(count.get(k)||0)+1);
 }
 return [...count].map(([k,w])=>[Math.floor(k/3),k%3,w]);
}
function exactTwo(code,Q,q,x,y){
 const A=seven(code,Q),N=(1<<A.length)-1,D=ends(A),S=ends(A,true);
 const bits=u=>u?Array.from(u.toString(2),Number):[];
 const L=types(bits(x)),R=types(bits(y).reverse().map(b=>1-b));
 let total=0;
 for(let s=0;s<=N;s++){
  const t=N^s,h=s?sub(D,s,N):1,j=t?sub(D,t,N):1,e=sub(D,s,q),a=sub(S,t,q^N);
  for(const [le,la,lw] of L)for(const [re,ra,rw] of R){
   const p=re!==2?re*h:s?e:le===2?1:le;
   const n=la!==2?la*j:t?a:ra===2?1:ra;
   total+=p*n*lw*rw;
  }
 }
 return total;
}
const twice={
 "127": {
  "code": 24,
  "Q": 45,
  "q": 125,
  "x": 0,
  "y": 0,
  "h": 75
 },
 "373": {
  "code": 24,
  "Q": 1,
  "q": 17,
  "x": 1,
  "y": 0,
  "h": 51
 },
 "439": {
  "code": 24,
  "Q": 5,
  "q": 106,
  "x": 0,
  "y": 0,
  "h": 101
 },
 "839": {
  "code": 24,
  "Q": 3,
  "q": 126,
  "x": 0,
  "y": 2,
  "h": 123
 },
 "1061": {
  "code": 24,
  "Q": 3,
  "q": 56,
  "x": 1,
  "y": 0,
  "h": 123
 },
 "3017": {
  "code": 24,
  "Q": 2,
  "q": 8,
  "x": 1,
  "y": 1,
  "h": 109
 },
 "4951": {
  "code": 24,
  "Q": 2,
  "q": 16,
  "x": 0,
  "y": 4,
  "h": 109
 },
 "5399": {
  "code": 24,
  "Q": 2,
  "q": 20,
  "x": 0,
  "y": 5,
  "h": 109
 },
 "5801": {
  "code": 24,
  "Q": 1,
  "q": 47,
  "x": 0,
  "y": 12,
  "h": 51
 },
 "8629": {
  "code": 24,
  "Q": 1,
  "q": 81,
  "x": 0,
  "y": 19,
  "h": 51
 },
 "11071": {
  "code": 24,
  "Q": 2,
  "q": 80,
  "x": 0,
  "y": 13,
  "h": 109
 },
 "11689": {
  "code": 24,
  "Q": 2,
  "q": 75,
  "x": 0,
  "y": 18,
  "h": 109
 },
 "69859": {
  "code": 24,
  "Q": 1,
  "q": 69,
  "x": 0,
  "y": 128,
  "h": 51
 },
 "209809": {
  "code": 24,
  "Q": 1,
  "q": 124,
  "x": 0,
  "y": 1569,
  "h": 51
 },
 "421711": {
  "code": 24,
  "Q": 1,
  "q": 43,
  "x": 0,
  "y": 859,
  "h": 51
 },
 "658943": {
  "code": 24,
  "Q": 3,
  "q": 122,
  "x": 0,
  "y": 1761,
  "h": 123
 },
 "1017953": {
  "code": 24,
  "Q": 1,
  "q": 41,
  "x": 0,
  "y": 1806,
  "h": 51
 },
 "1840847": {
  "code": 24,
  "Q": 3,
  "q": 60,
  "x": 0,
  "y": 3149,
  "h": 123
 },
 "14884121": {
  "code": 24,
  "Q": 1,
  "q": 37,
  "x": 1,
  "y": 9540,
  "h": 51
 }
};
for(const [p,{code,Q,q,x,y,h}] of Object.entries(twice)){
 assert.equal(sub(ends(seven(code,Q)),127,127),h);
 assert.equal(exactTwo(code,Q,q,x,y),Number(p));
}
for(const [c,p] of [[24,29],[81,31]]){const A=board(6,c);A[2]^=1<<4;A[4]^=1<<2;assert.equal(sub(ends(A),63,63),p);}

function run(X){
 const hit=new Uint8Array(X+1),F=new Int32Array(X+1);
 for(let u=2;u<=X;u++)F[u]=F[u>>1]+(u&1?0:(u>>1)+(u>>1&1));
 const prime=new Uint8Array(X+1);prime.fill(1,2);
 for(let p=2;p*p<=X;p++)if(prime[p])for(let q=p*p;q<=X;q+=p)prime[q]=0;
 function mark(n){if(n>0&&n<=X&&(prime[n]||(n%7===0&&prime[n/7])))hit[n]=1;}
 for(const {K,z,L,R,a,b} of profiles){
  mark(K);
  // In zero-slope axes the whole value is divisible by 23.
  if(!L){assert.equal(K%23,0);assert.equal(a%23,0);}
  if(!R){assert.equal(K%23,0);assert.equal(b%23,0);}
  if(L>0)for(let x=1,lim=Math.floor((X-K)/L);x<=lim;x++)mark(K+L*x+23*F[x]+a*(x&1));
  if(R>0)for(let y=1,lim=Math.floor((X-K)/R);y<=lim;y++)mark(K+R*y+23*F[y]+b*(y&1));
  for(let x=1,lim=Math.floor((X-K-R)/(z+L));x<=lim;x++){
   const base=K+L*x+23*F[x]+a*(x&1),d=R+z*x,ymax=Math.floor((X-base)/d);
   for(let y=1;y<=ymax;y++)mark(base+d*y+23*F[y]+b*(y&1));
  }
 }
 hit[23]=1; // unchanged count realized by padding
 for(const cap of [10000,100000,1000000,Math.floor(X/7)].filter((x,i,a)=>7*x<=X&&a.indexOf(x)===i)){
  let t=0,a=0,b=0,ab=0,first=[];
  for(let p=23;p<=cap;p++)if(prime[p]){t++;a+=hit[p];b+=hit[7*p];ab+=hit[p]&&hit[7*p];if(!hit[p])first.push(p);if(!hit[7*p])first.push(7*p);}
  if(cap===3000000){assert.deepEqual([t,a,b,ab],[216808,216789,216806,216787]);assert.deepEqual(first.slice().sort((a,b)=>a-b),[29,31,...Object.keys(twice).map(Number)].sort((a,b)=>a-b));}
  console.log({cap,t,a,b,ab,first});
 }
}
console.log({profiles:profiles.length});run(21000000);

```
