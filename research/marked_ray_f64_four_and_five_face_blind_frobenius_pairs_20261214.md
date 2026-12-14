# The first moving rank need not detect later Frobenius twins: the 65-point line

The [quadratic Frobenius cycle index](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) and [cross-ratio proof](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md) show that over \(\mathbf F_{64}\) the first moving rank is four, with three exchanged pairs. Nevertheless, some moved six-banks have identical **five-decks**, hence also identical four-decks. The difference between the two notions of “first” matters: finding a moving class at a lower rank does not ensure that it reads every higher-rank class.

## Exact census at the first possible failure size

Let \(\sigma(x)=x^8\) on \(\mathbf P^1(\mathbf F_{64})\). A \(j\)-deck is the multiset of projective orbits of the \(j\)-subsets of the bank. Up to bank projectivity and exchange of a bank with its twin, the complete counts for moved banks are:

| bank size | normalized subsets checked | pairs with equal four-decks | of those, equal five-decks |
|---:|---:|---:|---:|
| 4 | 62 | 0 | not applicable |
| 5 | 1,891 | 0 | not applicable |
| 6 | 37,820 | 7 | 6 |

For example, using binary-polynomial addresses modulo \(X^6+X+1\), take
\[
 S=\{\infty,0,1,2,5,14\},\qquad \sigma S=\{\infty,0,1,12,18,14\}.
\]
Normalize every ordered triple to \((\infty,0,1)\); the least sorted tuple of leftover points (using lexicographic order on their decimal strings) is a complete orbit key. The keys for the banks are \((12,14,38)\) and \((12,14,18)\), so they are not projectively equivalent. Both have the five-deck with keys
\[
 (12,14), (12,18), (12,20), (12,23), (14,34), (14,37),
\]
once each. In particular the equality is not a zero-deck phenomenon and does not require repeated classes. To see that a five-deck determines the four-deck at bank size six, sum the four-decks inside the five-cards: each four-face is counted twice, independent of stabilizers. The least-size assertion needs the enumeration at size five; size four cannot have an equal four-deck unless the projective classes coincide.

## Integral signatures and infinite propagation

A moved bank can be hidden even though the rank-four negative space is nonzero. In the [17-point up/down calculation](https://github.com/eliottcassidy2000/math/blob/5f47ac0c7228e584e5a63a345de6ce05be79cf19/research/marked_ray_frobenius_six_face_detection_and_deletion_decks_20261214.md), the antisymmetric dimensions were two all the way up, and every signal came from rank six. Here the difference of the two normalized orbit distributions for a blind pair is orthogonal to the image of the four-face up map. For a five-deck-blind pair at rank six the same difference lies in the kernel of the single-step down map from rank six to five: this is a primitive rank-six difference. To check the normalization, use the indicator of each full labeled orbit divided by its size. Pairing a lifted class indicator with this normalized distribution returns the number of such faces in any bank from the orbit.

The \(\mathbf F_{64}\) example persists over every \(\mathbf F_{2^{2m}}\) with \(m\equiv3\pmod6\). The field then contains \(\mathbf F_{64}\), and the quadratic involution restricts to eighth power. A projectivity carrying three distinct points of the subfield line to three subfield points is defined over the subfield, by uniqueness of triple normalization. It follows that the banks stay distinct and the equal five-decks stay equal. Likewise the \(\mathbf F_{16}\) six-pairs persist for \(m\equiv2\pmod4\). In both families with \(2^m\ge8\), four-point classes already move, yet the five-face test fails on some six-banks. This is a projective reconstruction obstruction, not a new six-phase or five-phase difference-character claim.

## Replay

Every projective class of banks with at least three members has a representative containing \(\infty,0,1\), so the scan is exhaustive. The class of any four-face is the least member of its six anharmonic cross-ratios. Tests of deck equality compare counts against the permuted class counts, not the actual subsets or raw coordinate labels. The field modulus is irreducible: division by the irreducible degree-one, degree-two, and degree-three binary polynomials gives no zero remainder.

```js

function run(m=6,kmax=6,stop=false){
 const I=1<<m, V=Array.from({length:I+1},(_,i)=>i), pol={4:19,6:67,8:283,10:1033}[m];
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;a<<=1;if(a&I)a^=pol;b>>=1;}return r;}
 function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r;}
 const M=V.slice(0,I).map(a=>V.slice(0,I).map(b=>mul(a,b))), inv=V.slice(0,I).map(a=>pow(a,I-2)), F=V.map(a=>a===I?I:pow(a,1<<(m/2)));
 const det=(a,b)=>a===b?0:a===I||b===I?1:a^b;
 const tr=(a,b,c,x)=>x===a?I:M[M[det(x,b)][det(c,a)]][inv[M[det(x,a)][det(c,b)]]];
 const cls=V.slice(2,I).map(x=>Math.min(x,inv[x],x^1,inv[x^1],inv[x]^1,inv[inv[x]^1]));
 const cls4=x=>cls[x-2], isDiff=(d)=>Array.from(d).some((v,i)=>v!==d[F[i]]);
 function norm(A){
  let sig=null,k=A.length;
  for(let a of A)for(let b of A)if(b!==a)for(let c of A)if(c!==b&&c!==a){
   const v=A.filter(x=>x!==a&&x!==b&&x!==c).map(x=>tr(a,b,c,x)).sort((a,b)=>a-b).join(",");
   if(sig===null||v<sig)sig=v;
  }
  return sig;
 }
 const stat=[], cache=new Map(); const d5=A=> A.map((_,i)=>{ const B=A.filter((_,j)=>i!==j),key=[...B].sort((a,b)=>a-b).join(); if(!cache.has(key))cache.set(key,norm(B));return cache.get(key);}).sort().join(';');
 for(let k=4;k<=kmax;k++){
  let tested=0,blind=0;const seen=new Map(), examples=[];
  function rec(A,i){
   if(A.length===k){
    tested++;
    const cnt=new Int16Array(I);
    for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)for(let c=b+1;c<k;c++)for(let d=c+1;d<k;d++)
      cnt[cls4(tr(A[a],A[b],A[c],A[d]))]++;
    for(let j=0;j<I;j++)if(cnt[j]&&cnt[j]!==cnt[cls4(F[j])])return false;
    blind++;
    const x=norm(A),y=norm(A.map(x=>F[x]));
    if(x!==y&&!seen.has(x)){
      seen.set(x,y);seen.set(y,x);
      examples.push({A,image:A.map(x=>F[x]),x,y,blind5:k===6&&d5(A)===d5(A.map(x=>F[x])),deck5:k===6?[d5(A),d5(A.map(x=>F[x]))]:[],deck:[...cnt].flatMap((x,i)=>x?[[i,x]]:[])});
      return stop;
    }
    return false;
   }
   for(;i<I;i++)if(rec([...A,i],i+1))return true;
   return false;
  }
  rec([I,0,1],2);stat.push({k,tested,blind,pairs:seen.size/2,examples});
  if(stop&&seen.size)return stat;
 }
 return stat;
}
const out=run();
if(JSON.stringify(out.map(r=>[r.tested,r.pairs]))!==JSON.stringify([[62,0],[1891,0],[37820,7]]))throw Error("four-deck census");
if(out[2].examples.filter(x=>x.blind5).length!==6)throw Error("five-deck census");
```
