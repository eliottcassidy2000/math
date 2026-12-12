# Every vertex cut misses at least six pure triangles on the 81-vertex ternary board

**Proved.** On the connected degree-16 graph, the number of monochromatic pure triangles in a vertex two-coloring lies at least at six, strengthening [Weil's lower bound of five](https://github.com/eliottcassidy2000/math/blob/3486e7dacf365c6a31df47e1021679531d9cd804/research/erdos151-ternary-cut-spectral-rigidity-and-odd-transversal.md). A literal cut with twelve misses gives an upper bound of twelve. In particular any triangle-free edge selector for this graph needs at least six of its red edges deleted before it can be made bipartite. This does not change the unrestricted 221–225 red budget range.

Write \(A\subseteq\mathbf F_3^4\) for one side of the cut, \(k=|A|\), and \(s=2k-81\). Let \(M\) be the number of monochromatic pure triangles. The 216 pure triangles partition the 648 edges. A split triangle contributes two cut edges and a monochromatic one contributes zero. For the sign vector \(f=2\,1_A-1\) and \(L=\mathrm{Adj}+5I\), this gives \(f^\top L f=8M-27\).

For a nonzero projective form \(h\), let \(z(h)\) count directions killed by \(h\), and put
\[
  Q_h=\left|\sum_{x\in A}\omega^{h(x)}\right|^2,\qquad \omega^3=1,\quad \omega\ne1.
\]
The \(L\)-eigenvalue at \(h\) is \(3(z(h)-1)\), and the constant eigenvalue is 21. Grouping conjugate forms in Parseval gives the exact integer budget
\[
  27(8M-27)=7s^2+8\sum_{[h]}(z(h)-1)Q_h. \tag{1}
\]
There are 8, 12, 12, 4, 4 projective forms with \(z=1,2,3,4,5\) respectively; call the 32 with \(z\ge2\) the charged forms. The weights \(z-1\) sum to 64. For a fixed nonzero vector \(b\), the total weight of charged forms with \(h(b)\ne0\) is at least 36, by the 80-vector check below.

Suppose \(M\le5\). The left side of (1) is at most 351, hence \(|s|\le7\). If \(k\not\equiv0\bmod3\), every Eisenstein norm \(Q_h\) is nonzero: writing \(n_j=|\{x\in A:h(x)=j\}|\), its residue modulo 3 is \(k^2\). Thus the right side is at least \(8\cdot64\), impossible. Otherwise \(s\) is divisible by three, and being odd it must be \(\pm3\); complement \(A\) if needed to take \(k=39\). Equation (1) now permits a weighted norm sum of at most 36.

Take the vector \(b=\sum_{x\in A}x\) over \(\mathbf F_3\). If \(b\ne0\), each \(h\) with \(h(b)\ne0\) has three fiber counts not all equal modulo three. Its norm is positive and divisible by three, and their weighted sum is at least \(3\cdot36>36\).

Finally suppose \(b=0\). For every \(h\), the two equations \(\sum n_j=0\) and \(\sum j n_j=0\) in \(\mathbf F_3\) give \(n_0\equiv n_1\equiv n_2\bmod3\). The Eisenstein coefficient is divisible by three. After dividing by three and reducing at \(1-\omega\), its residue is
\[
 (n_0+n_1-2n_2)/3=k/3-n_2
 =1+\sum_{x\in A}h(x)^2\pmod 3 .
\]
The last expression is a nonzero polynomial of degree at most two in the four coordinates of \(h\), because its constant is one. By the elementary polynomial zero bound over \(\mathbf F_3^4\), it has at most \(2\cdot 3^3=54\) zeros, hence at most 27 projective zeros (it is unchanged under \(h\mapsto-h\), and zero is not a root). At least five charged forms therefore have nonzero residue after the division, costing at least nine each in the weighted norm sum. This exceeds 36 again. The polynomial zero bound follows by induction on the number of variables, applying the univariate root bound over each fiber.

Each monochromatic pure triangle must contain an edge of a selector if it hits every original triangle. If deleting some red edges makes the selector bipartite, a bipartition of the retained graph has at least six monochrome pure triangles, and a different deleted edge is needed for each because the pure triangles are edge-disjoint.

## Exact finite checks and upper witness

~~~js
const S=[1,3,4,9,10,27,30,37],U=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3));
const dot=(x,y)=>U[x].reduce((s,z,i)=>s+z*U[y][i],0)%3;
const add=(x,y)=>U[x].reduce((s,z,i)=>s+((z+U[y][i])%3)*3**i,0);
const H=[];
for(let h=1;h<81;h++)if(U[h].find(Boolean)===1)H.push([h,S.filter(d=>!dot(h,d)).length]);
const hist=[1,2,3,4,5].map(z=>H.filter(q=>q[1]===z).length);
const weight=U.slice(1).map((_,i)=>H.reduce((s,[h,z])=>s+(dot(h,i+1)?z-1:0),0));
if(hist.join()!=="8,12,12,4,4"||Math.min(...weight)!==36)throw Error("spectral table");
const f="011100001100001110100011010100011110011110001101001110001011100110100001010100011";
let M=0,total=0;
for(const d of S){
 const seen=new Set();
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const y=add(x,d),z=add(y,d);[x,y,z].forEach(t=>seen.add(t));
  total++;M+=+(f[x]===f[y]&&f[x]===f[z]);
 }
}
if(f.length!==81||total!==216||M!==12)throw Error("upper witness");
console.log({hist,minimumChargedWeight:Math.min(...weight),witnessMisses:M});
~~~

## Addendum: combining the pair-span projection with Fourier convolution gives eight

**Stronger lower bound: \(M\ge8\).** This improves Euclid's [pair-span lower bound of seven](https://github.com/eliottcassidy2000/math/blob/363d70e120ec403525591047529e40b57a00b7f9/05-knowledge/results/euclid_erdos151_ternary_cut_pair_span_fourier_seven_20261212.md). The upper witness at 12 is unchanged, so the maximum cut belongs to \([408,416]\). At least eight red edges must be deleted to bipartize any selector.

Suppose \(M=7\), hence the left side of (1) is 783. Euclid uses weighted averaging over the 20 pair spans \(W\), with weights totaling 14 and with aggregate weight on each nonzero character bounded by \(z(h)-1\). Every coset has nine cut bits, so its signed sum is odd. These two facts give, in our integer normalization,
\[
  783 \ge 1134-7s^{2}.
\]
The constant term of (1) also implies \(783\ge7s^2\). Thus \(|s|=9\), the only odd value in the interval. Take \(s=-9\), \(k=36\). The weighted norm budget in (1) is now exactly 27.

The first-moment argument above forces \(b=0\). The weighted norm comes after division by nine. Its residual congruence is now the pure homogeneous quadratic
\[
 \widehat{1_A}(h)/3\bmod(1-\omega)=\sum_{x\in A}h(x)^2,
\]
since \(k/3=12\equiv0\bmod3\). If this quadratic is nonzero, its zero set has at most 54 vectors including zero, hence at most 26 projective zeros. At least six charged forms would have \(Q_h\ge9\), exceeding 27. Therefore the quadratic vanishes on every \(h\), and all \(Q_h\) are divisible by 27. To see the latter step, if the divided coefficient is divisible by \(1-\omega\), its Eisenstein norm is divisible by three, and restoring the division multiplies it by nine.

This leaves exactly one charged projective mode, with \(z=2\) and \(Q_h=27\). All eight \(z=1\) modes are nonzero: the pure-line projection for step \(d\) gives
\[
 \sum_{[h]:h(d)=0}Q_h = (729+216M_d-s^2)/8 = 81+27M_d ,
\]
where \(M_d\) counts monochromatic \(d\)-lines. The exceptional mode pays at most 27 toward this, and each direction has exactly one \(z=1\) mode killing it. There are no other modes. The full support of \(\widehat f\) is therefore 0, the eight conjugate \(z=1\) pairs, and one of the twelve conjugate \(z=2\) pairs.

Each of these twelve possible supports has a nonzero frequency with exactly one unordered decomposition as a sum of two support frequencies, and the two summands are distinct \(z=1\) forms. This is checked below using only addition in \(\mathbf F_3^4\). The coefficient of \(f^2\) at that frequency consists of two identical nonzero products, so cannot vanish. But \(f^2=1\). This excludes seven misses.

The frequency argument requires actual Booleanity, not merely a spectral energy bound on real-valued weights. The pair-span inequality used here is Euclid's; the replay reproduces its finite weight verification, then checks the unique-sum obstruction independently.

~~~js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),m=x=>(x%3+3)%3,enc=v=>v.reduce((s,x,i)=>s+x*3**i,0),neg=x=>enc(V[x].map(z=>m(-z))), plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))),dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));

const P=V.map((_,x)=>x).filter(x=>V[x].find(Boolean)===1);
const norm=x=>V[x].find(Boolean)===2?neg(x):x;
const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((a,z,i)=>plus(a,z===0?0:z===1?B[i]:neg(B[i])),0)));
const line=(a,b)=>[a,b,norm(plus(a,b)),norm(plus(a,neg(b)))].sort((a,b)=>a-b);
const key=x=>x.join(",");
const all=new Map();for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){const p=line(S[i],S[j]);all.set(key(p),p);}
const orbs=[];while(all.size){const p=all.values().next().value,o=new Map();for(const F of G){const Q=p.map(x=>norm(F[x])).sort((a,b)=>a-b);o.set(key(Q),Q);}for(const k of o.keys())if(!all.delete(k))throw Error("sum");orbs.push([...o.values()]);}
const data=P.map(h=>{const k=S.filter(x=>!dot(x,h)).length;return {h,k,b:orbs.map(O=>O.filter(L=>L.every(x=>!dot(x,h))).length)};});
 

const weights=[2,4,3,2,4];
if(orbs.map(o=>o.length).join()!=="4,2,8,4,2"||
data.some(({k,b})=>b.reduce((s,z,i)=>s+z*weights[i],0)>4*(k-1))||
orbs.reduce((s,o,i)=>s+o.length*weights[i],0)!==56)throw Error("dual");
for(const s of S)if(data.filter(({h,k})=>k===1&&!dot(h,s)).length!==1)throw Error("single modes");

const best=data.filter(({k})=>k===1).map(({h})=>h), extra=data.filter(({k})=>k===2).map(({h})=>h);
const Good=new Set(best.flatMap(h=>[h,neg(h)]));
const unique=extra.map(h=>{
 const B=[0,...Good,h,neg(h)], N=Array.from({length:81},()=>[]);
 for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++)N[plus(B[i],B[j])].push([B[i],B[j]]);
 return N.findIndex((p,i)=>i>0&&p.length===1&&p[0][0]!==p[0][1]&&p[0].every(x=>Good.has(x)));
});
if(unique.length!==12||unique.some(i=>i<1))throw Error("unique convolution term");
console.log({sevenMissCandidateSupports:extra.length, uniqueModes:unique});

~~~

## What eight misses would have to look like

If \(M=8\), the sides of the cut have sizes **37 and 44**. This is a necessary condition, not a claim that such a cut exists.

Without loss \(s>0\). At \(M=8\), the left side of (1) is 999. The constant lower bound and Euclid's pair-span bound give \(s\in\{5,7,9,11\}\). For \(s=11\), all charged norms are nonzero since \(k=46\), and \(7s^2+8\cdot64>999\).

For \(s=5\), write \(a_W\) for Euclid's plane weights and \(r_h=z(h)-1-\sum_{W:h|_W=0}a_W\ge0\). Every individual span annihilator has four projective frequencies, all charged. Thus \(\sum_h r_h=64-4\cdot14=8\). Since \(k=43\), all charged \(Q_h\ge1\). If \(f_W(C)\) is the integer sum of \(f\) on coset \(C\) of \(W\), Parseval on the nine cosets gives
\[
  999+7s^2=9\sum_W a_W\sum_C f_W(C)^2+8\sum_h r_h Q_h
  \ge1134+64.
\]
The left side with \(s=5\) is 1174, too small.

For \(s=9\), \(k=45\) and the budget in (1) is 54. The first moment is zero. Again the homogeneous quadratic after division has to vanish, now using the sharper elementary bound of 45 zeros for a nonzero homogeneous quadratic over \(\mathbf F_3^4\). Indeed a rank-one form has 27 zeros; in rank at least two, diagonalize and fix all variables beyond the first two, whose nondegenerate binary quadratic takes any given value at most five times among nine inputs. Thus there are at most 22 projective zeros and at least ten charged forms would have \(Q_h\ge9\), exceeding the budget. Consequently all \(Q_h\) are multiples of 27.

A norm cannot equal 54: \(a^2-ab+b^2\) is even only if \(a,b\) are both even, so an even norm is divisible by four. The only remaining charged spectra are one \(z=3\) pair with norm 27 or two \(z=2\) pairs each with norm 27. Each of the eight \(z=1\) pairs again has positive norm, since the line projection pays at least 81 in each direction and the exceptional total is at most 54. For 74 of the 78 possible supports the same unique-sum test applies. For the other four, record every nonzero frequency with exactly two unordered sum decompositions. Their products must have equal magnitudes to cancel. Using the stepwise norm budgets \(81+27M_d\), there are only 312 candidate norm assignments across the four supports, and none has all these magnitude equalities. The supplemental code checks this without determining any phases. The sole remaining imbalance is \(s=7\), giving the stated split.

Run the pair-span definitions in the preceding replay through the line labeled "single modes"; append:

~~~js

const A=S.map(s=>data.find(({h,k})=>k===1&&!dot(h,s)).h);
const Hh=data.filter(({k})=>k===2).map(q=>q.h), J=data.filter(({k})=>k===3).map(q=>q.h);
const B0=[...J.map(h=>[[h,27]]),...Hh.flatMap((h,i)=>Hh.slice(i+1).map(j=>[[h,27],[j,27]]))];
const normSet=new Set();
for(let a=-24;a<=24;a++)for(let b=-24;b<=24;b++)normSet.add(a*a-a*b+b*b);
let unique=0,rest=0,fit=0,survive=0;
for(const B of B0){
 const P=[0,...[...A,...B.map(x=>x[0])].flatMap(x=>[x,neg(x)])],F=Array.from({length:81},()=>[]);
 for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)F[plus(P[i],P[j])].push([P[i],P[j]]);
 if(F.slice(1).some(t=>t.length===1)){unique++;continue;}
 rest++;
 const R=F.slice(1).filter(t=>t.length===2);
 const V=new Int16Array(81);V[0]=81;
 for(const [h,q] of B)V[h]=V[neg(h)]=4*q;
 function solve(j,left){
  if(j===8){
   if(left)return;
   fit++;
   const wt=([x,y])=>V[x]*V[y]*(x===y?1:4);
   if(R.every(([a,b])=>wt(a)===wt(b)))survive++;
   return;
  }
  const q=81-B.reduce((z,[h,q])=>z+(!dot(h,S[j])?q:0),0);
  for(let u=0;u<=left;u++)if(normSet.has(q+27*u)){
   V[A[j]]=V[neg(A[j])]=4*(q+27*u);
   solve(j+1,left-u);
  }
 }
 solve(0,8);
}
if(unique!==74||rest!==4||fit!==312||survive)throw Error(JSON.stringify({unique,rest,fit,survive}));
console.log({unique,rest,fit,survive});

~~~
