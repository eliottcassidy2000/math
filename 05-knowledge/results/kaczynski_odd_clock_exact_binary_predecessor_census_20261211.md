# Exact binary predecessor ambiguity at widths five, seven and nine

2026-12-11. Extend [Hadamard's single-vector error bound](hadamard_odd_clock_suffix_history_tomography_20261211.md) and [Euler's exact pair overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1796992014988639) to the whole posterior candidate count, rather than just two histories at a time. This is a first-digit experiment with a fixed present slot and independent uniform samples from the unknown predecessor's binary image.

At width five, a **single binary vector never identifies a unique predecessor**. It leaves four candidates with probability \(1/4\) and two with probability \(3/4\). After \(\ell\ge1\) independent sampled vectors, the exact probability of unique identification is \(1-3\,2^{-\ell}+2\,4^{-\ell}\). Under uniform prior on the four physical predecessors, the optimal success probability, even when guessing among ties, is \(1-\tfrac32\,2^{-\ell}+\tfrac34\,4^{-\ell}\). This does not rule out further information in higher digits of one full 2-adic vector.

## All predecessor intersections reduce to one rank per arity

Fix the terminal slot \(i\), put \(s=m-1\), and for each prospective predecessor \(j\) let \(K_j=\ker W_{ji}\) inside the terminal binary paired-sum module. A candidate is compatible exactly when all samples lie in \(K_j^\perp\). Let
\[
 R(t)=\dim_{\mathbb F_2}(K_{j_1}+\cdots+K_{j_t}),\qquad a=R(1).
\]
Permuting the other labels while fixing \(i,*\) shows there is just one rank per arity. If \(Z\) is the number of surviving wrong predecessors, then for \(0\le j\le s-1\)
\[
 \mathbb E\binom Zj=\binom{s-1}j\,2^{-\ell(R(j+1)-a)}.
\]
Indeed the codimension for any specified set of \(j\) tests inside the true image is \(R(j+1)-a\). Thus the exact distribution is obtained by binomial inversion, and the unique probability by \(\sum_j(-1)^j\mathbb E\binom Zj\). The result accounts for all higher dependencies among candidate tests; treating their pair overlaps as independent is not valid.

At width five the terminal coordinates can be identified with the six edges on the four remaining physical labels: the edge is the paired edge after deleting the two attachments to \(i,*\). For predecessor \(j\), the six-orbit generator in these coordinates is exactly the three-edge star at \(j\). The four normals have rank three with their total sum zero; any three are independent, as a nontrivial proper vertex cut is nonzero. Conditional on the true constraint, the other three checks sum to zero and any two are independent. With \(\ell\) vectors the checks take values in \(\mathbb F_2^\ell\), so a given other normal vanishes with probability \(2^{-\ell}\) and any two vanish together with probability \(4^{-\ell}\), which then forces all three. This gives the stated width-five formulas (guess uniformly among the compatible candidates, since each likelihood is the same).

The exact rank profiles at widths 5, 7, 9 are
\[
 (1,2,3,3),\quad (10,19,27,32,35,35),\quad
 (105,195,271,323,356,375,385,385).
\]
The final increment is zero at every width: fix the residual frozen matching behind a generator of K_j. The four unfrozen labels carry the same edge-star relation as at width five, and their four stars sum to zero. Hence each generator of K_j lies in the sum of the other predecessor kernels. Consequently exactly one eliminated candidate is impossible when every other candidate is compatible. The other rank values for widths seven and nine are finite, not a proof of a pattern at larger widths.

## Exact replay

The following generates the physical matchings, forms the paired-sum basis for terminal slot zero, and computes the ranks by binary elimination. A \(K_j\)-generator is the sum of the three distinct coordinates on an all-external orbit of \(\{0,j,*\}\).

```js
function test(m){
const rows=[];function mat(f,p){if(!f.length){rows.push(p);return;}let [i,...r]=f;for(let j of r){let q=p.slice();q[i]=j;q[j]=i;mat(r.filter(k=>k!=j),q)}}mat(Array.from({length:m+1},(_,i)=>i),[]);
const I=new Map(rows.map((p,i)=>[p.join(),i])),rename=(p,f)=>p.reduce((q,j,i)=>(q[f(i)]=f(j),q),[]),star=m,swap=(j,k)=>i=>i===j?k:i===k?j:i;
const V=rows.map((p,i)=>p[0]!=star?[i,I.get(rename(p,swap(0,star)).join())].sort((a,b)=>a-b).join():null),U=[...new Set(V.filter(Boolean))],J=new Map(U.map((u,i)=>[u,i]));
const K=[];
for(let j=1;j<m;j++){let S=new Map;for(let p of rows){if(p[0]===star||p[j]===star||p[j]===0)continue;const group=[],t=[0,j,star];for(let a of t)for(let b of t)if(a!=b){let c=t.find(x=>x!=a&&x!=b);group.push(I.get(rename(p,i=>i==0?a:i==j?b:i==star?c:i).join()))}let k=Math.min(...group);S.set(k,[...new Set(group.map(i=>J.get(V[i])))].reduce((x,i)=>x|(1n<<BigInt(i)),0n));}K.push([...S.values()]);}
function rank(v){const P={};let k=0;for(let x of v){while(x){let h=(x&-x).toString();if(P[h])x^=P[h];else{P[h]=x;k++;break;}}}return k;}
const a=K[0].length;let rr=K.map((_,i)=>rank(K.slice(0,i+1).flat()));return {m,a,rr,K:m<7?K.map(x=>x.map(y=>y.toString(2))):null};}
for(const [m,expected] of [
 [5,[1,2,3,3]],[7,[10,19,27,32,35,35]],
 [9,[105,195,271,323,356,375,385,385]]
]) if(test(m).rr.join()!==expected.join())throw Error("rank mismatch");

```
