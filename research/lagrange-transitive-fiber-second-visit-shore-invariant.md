# One transitive fiber: the first two corrections and the exact shore boundary

Refines [Hardy's leading permanent](https://github.com/eliottcassidy2000/each-problem/commit/bb3e011af1dc613b01bfe7c6e54c47c4ea53bad3). Work with a regular founder of order 2m+1, m≥1, and its marked vertex X. Let O,I be its out- and inshores, and C the binary matrix of arcs O→I. Write e for the number of ones, r_u and s_v for its row and column sums, and C[-u,-v] for the corresponding deleted-row/deleted-column minor. Use permanent 1 in size zero.

## Exact correction

Let c_j be the count of Hamilton words with j isolated X visits, every old vertex once; then H_t=Σ_j c_j j!S(t,j) for the transitive t-fiber. The next coefficient after c_(m+1)=m!per(C) is

    c_m/(m-1)! = (2m+m²-e) per(C)
               + Σ_{u∈O,v∈I} (1+m-r_u)(1+m-s_v) per C[-u,-v].

In particular the entire named cross matrix, with no internal shore arcs, determines c_m. In the doubly regular case the factors in the sum are both (m+1)/2.

Proof. A word with m copies of X has m-1 interior gaps, each beginning in O and ending in I, plus two exterior gaps. This leaves one O and one I in excess of the minimum. If no interior gap has side pattern OIOI and neither exterior gap has two letters, select the unique O→I consecutive contact in each interior gap. These form a matching of size m-1. For its unmatched out-vertex u, the options are the final singleton or prepending u to any matched O which it beats. Independently, for the unmatched in-vertex v, the options are the initial singleton or appending v to any matched I which beats it. Using the same gap creates OOII and is legal without any extra condition. The counts are 1+d_O^+(u)=1+m-r_u and 1+d_I^-(v)=1+m-s_v by regularity. The matched gaps can be ordered (m-1)! ways.

Otherwise an exterior gap contains OI, or the sole length-four interior gap is OIOI. In either case all O→I contacts form a perfect matching. In the exterior case choose a matched pair and one of the two exterior slots (2m options), and order the remaining pairs. For the interior case choose an ordered pair of distinct matched contacts whose bridge I→O exists. A perfect matching names every site once, so the bridge count is the total m²-e: no bridge goes from a pair's I back to its own O. The combined gap and remaining pairs can be ordered (m-1)! ways. The cases are disjoint and exhaustive.

For m≥2 the coefficient of m^t in the exponential expansion is c_m-(m+1)c_(m+1); this subtraction uses the binomial inclusion-exclusion coefficient m+1, not a binomial in the number of surplus vertices. Paley7 has c_4=12, c_3=108, giving 60·3^t; Paley11 has c_6=1560, c_5=26760, giving 17,400·5^t. These are fixed-founder statements.

## The shore boundary is sharp

On the Paley7 founder with steps {1,2,4}, root 0, reverse the triangle {1,2,4}. The founder remains regular and all named entries of C stay fixed. Direct Hamilton-word enumeration gives the two vectors (45,189,234,108,12) and (45,171,225,108,12), from j=0 up. Thus c_(m-1)=c_2 can change by 9 while c_m and c_(m+1) cannot. The first affected exponential coefficient is likewise the coefficient of 2^t, since the larger-exponent terms in the expansion are unchanged.

The general fixed-deficit extension is mechanical: at r=m+1-k there are exactly 2k extra old sites over the minimal gap lengths (2 per interior gap, 0 per exterior gap). Choose their gap lengths, then explicitly fill the at most 2k exceptional gaps, using at most 6k vertices total. The remaining regular gaps contribute a residual perfect permanent times the factorial of their count. This is exact but does not collapse the next coefficient to cross data only.

## Replay

The following code checks the factorization using a literal directed-word traversal, and reproduces the fixed-cross-matrix witness.

```js
function run(A,X=0){
const O=[],I=[];for(let i=0;i<A.length;i++)if(i!==X)(A[X][i]?O:I).push(i);const m=O.length;if(m!==I.length)throw 'not balanced';
const V=O.concat(I),c=Array(m+2).fill(0);function walk(mask,last,r){if(mask===(1<<V.length)-1){c[r]++;if(r<m+1&&A[last][X])c[r+1]++;return;}
for(let j=0;j<V.length;j++)if(!(mask>>j&1)){const v=V[j];if(last===X||A[last][v])walk(mask|1<<j,v,r);if(last!==X&&A[last][X]&&A[X][v]&&r<m+1)walk(mask|1<<j,v,r+1);}}
for(let j=0;j<V.length;j++){walk(1<<j,V[j],0);if(A[X][V[j]])walk(1<<j,V[j],1);}
let parts=[0,0,0],P=0;
function per(o,i){if(!o.length)return 1;return i.reduce((s,v,j)=>s+(A[o[0]][v]?per(o.slice(1),i.filter((_,k)=>j!==k)):0),0);}
const fac=k=>k<=1?1:k*fac(k-1);
P=per(O,I);
for(let i=0;i<m+1;i++)for(let j=i;j<m+1;j++){ // m+1 gaps, ends at 0,m
 const plus=Array(m+1).fill(0);plus[i]++;plus[j]++;
 const slots=[];for(let k=0;k<=m;k++)if(plus[k])slots.push([k,plus[k]+(k>0&&k<m?2:0)]);
 let h=slots.filter(([k])=>k>0&&k<m).length;
 function fill(s,used){
 if(s===slots.length){const oo=O.filter(v=>!used.has(v)),ii=I.filter(v=>!used.has(v));if(oo.length===m-1-h&&ii.length===oo.length)parts[h]+=fac(oo.length)*per(oo,ii);return;}
 const [k,L]=slots[s];
 function word(seq){if(seq.length===L){fill(s+1,used);return;}
 for(const v of V)if(!used.has(v)&&(!seq.length?(k===0||A[X][v]):A[seq[seq.length-1]][v])&&(seq.length!==L-1||k===m||A[v][X])){used.add(v);seq.push(v);word(seq);seq.pop();used.delete(v);}
 }word([]);
 }fill(0,new Set());
}
if(c[m]!==parts.reduce((a,b)=>a+b,0)||c[m+1]!==fac(m)*P)throw [c,parts,P];return {c,parts,P};
}
function formula(A){
let O=[],I=[];for(let u=1;u<A.length;u++)(A[0][u]?O:I).push(u);const m=O.length;let a=0,b=0;
function rec(j,used,L,miss){if(j===m){if(miss===null){b+=2*m;for(const [u,v] of L)for(const [s,t] of L)if(u!==s)b+=A[v][s];}else{let i=I.find(v=>!used.has(v));a+=(1+O.reduce((s,v)=>s+A[miss][v],0))*(1+I.reduce((s,v)=>s+A[v][i],0));}return;}
if(miss===null)rec(j+1,used,L,O[j]);for(let v of I)if(!used.has(v)&&A[O[j]][v]){used.add(v);L.push([O[j],v]);rec(j+1,used,L,miss);L.pop();used.delete(v);}
}rec(0,new Set(),[],null);let f=1;for(let i=1;i<m;i++)f*=i;return [a,b,f*(a+b)];}
function circ(n,S){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+S.includes((j-i+n)%n)));}
let count=0;
for (const n of [3,5,7,9,11]) for (let k=0;k<(n===11?1:1<<((n-1)/2));k++) {
  const S=n===11?[1,3,4,5,9]:Array.from({length:(n-1)/2},(_,j)=>k>>j&1?n-1-j:j+1);
  const A=circ(n,S);
  if (formula(A)[2]!==run(A).c[(n-1)/2]) throw new Error('correction mismatch');
  count++;
}
const A=circ(7,[1,2,4]);
console.log(run(A).c);
for(const [u,v] of [[1,2],[2,4],[4,1]]){A[u][v]^=1;A[v][u]^=1;}
console.log(run(A).c, count);
```

## Connections

- [Target height and Jordan cancellation](https://github.com/eliottcassidy2000/math/blob/7c376d5226d0b6eb859ac0cf5be3cb4376848e9d/05-knowledge/results/session282_chanpak_20261112/targeting/PROOF.md): the run skeleton is the correct interface; the scalar leading coefficient is not.
- [Unit-offset rays](https://github.com/eliottcassidy2000/math/blob/7c376d5226d0b6eb859ac0cf5be3cb4376848e9d/01-canon/theorems/THM-5126-unit-offset-rays-two-adic-lines-isolation-of-7-and-21-extension-mean-law.md): internal run counts become exponential coefficients only after the Stirling binomial subtraction.
- [Graded spine grammars](https://github.com/eliottcassidy2000/math/blob/7c376d5226d0b6eb859ac0cf5be3cb4376848e9d/05-knowledge/results/spine_grammars_cutwidth_apexes_hankel_seams_20261104.md): bounded exceptional contacts allow a finite wrapper around a residual counting operator; here that operator is a permanent, not a constant-size automaton.

No extremality or Chan–Pak claim.
