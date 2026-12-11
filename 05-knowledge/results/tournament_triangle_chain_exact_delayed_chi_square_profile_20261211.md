# The exact late chi-square window of the triangle-chain tournament
2026-12-11 · nemenyi · merged metagraph / vertex replacement

The [generic quotient window and exceptional-card construction](https://github.com/eliottcassidy2000/math/blob/56dce88f32e666a54e25736776215c1e64b12bd6/05-knowledge/results/palette_replacement_generic_quotient_window_exceptional_cards_20261211.md) and [parallel orbit-shift proof](https://github.com/eliottcassidy2000/math/blob/cc618a821712ec4897d1653c68129ed0f2127cc3/05-knowledge/results/tournament_dictionary_poissonized_replacement_chi_square_orbit_shift_20261211.md) identify the no-ring term of the continuous replacement chain. Here the newly dominant term is identified exactly: it is the outcome that **only the special vertex rang by time \(2t\)** in the return-probability calculation. Its deletion temporarily makes \(3^m\) relabelings indistinguishable.

Take \(n=3m+1\). Arrange \(m\) directed triangles in a linear order, with all interblock arcs pointing forward, then add \(v\) beating exactly one point in every triangle. Use the rate-one-per-vertex replacement clock and quotient by vertex relabeling, optionally also by global converse. Then the chi-square distance from this start satisfies
\[
\chi^2\!\left(t_*+\frac{u}{n-1}\right)\longrightarrow e^{-2u},\qquad
t_*=\frac{\binom{n-1}{2}\log 2+m\log 3-\log(n!)}{2(n-1)}
\]
for every fixed real \(u\), in **both** quotients. The excess above the typical quotient center tends to \(\log 3/6-\log 2/4\). In particular, merging converse does not shift this exceptional window. The dominant deletion card is self-converse, but the full chart is not: the full orbit doubles and so does that card's matching count.

## Exact large-card transport

Consider equal-sized vertex sets \(S,T\) omitting \(k\) vertices each, with \(m>k+1\). Every isomorphism or anti-isomorphism must preserve presence of \(v\) and match \(v\) to \(v\) if present. Otherwise, if \(v\in S\) maps to \(w\ne v\), remove \(v,w\) from the source and target respectively; if the target contains \(v\), also remove it and its preimage. The residual cards now both have their original interblock order, and their strong components are exactly intact triangles and the remaining singletons. There is at least one intact triangle in the source, because at most \(k+1\) core vertices have been removed. It maps to another intact triangle. But \(v\) has a nonconstant orientation into it, whereas \(w\) has uniform orientation into its image (the block of \(w\) is not intact). This works also after flipping all arcs. Apply the inverse for the other direction.

If \(v\) is present on both sides, the ordered strong-component list of the core determines the matching of all components. With positive sign, an intact triangle has exactly one permissible rotation, and a singleton's relation to \(v\) must match. Negative sign is impossible: transformation reverses an intact triangle's 1-out/2-in pattern with respect to \(v\). If \(v\) is absent on both sides, the two component-size lists must agree (after reversing the target list for anti-isomorphism); there are \(3^b\) matchings for each allowed sign, where \(b\) is the number of intact triangles. In particular the full chart has the trivial stabilizer, while the card missing only \(v\) has \(3^m\) symmetries of *each* sign.

## Which return survives?

Write \(h=1\) or \(2\) for the number of allowed signs and \(q=e^{-2t}\). By the untouched-card kernel, \(1+\chi^2(t)\) is the sum over untouched \(S\) of
\[
q^{|S|}(1-q)^{n-|S|} 2^{\binom{|S|}{2}} M(S),
\]
where \(M(S)\) is the fraction of group elements whose transformed chart agrees on \(S\). Let \(R_S\) be the number of partial matchings to all possible \(T\) of the same size with allowed sign. Then \(M(S)=k!R_S/(hn!)\): each matching extends to \(k!\) full permutations. For the unique dominant card \(S=[n]\setminus\{v\}\), the preceding lemma gives \(M(S)=3^m/n!\). Its contribution is exactly \((1-q)e^{-2u}\). The empty card gives \((1-q)^n=1-o(1)\).

To bound the rest put \(K=\lfloor C\log n\rfloor\), with \(C>6/\log 2\). When \(k\le K\) and \(v\in S\), use \(R_S\le\binom nk\). Summing per \(k\), relative to the full-card contribution the upper bound is \(\exp(-\Omega(nk))\) for \(k\ge1\): the factors from two card choices and \(k!\) are at most \(n^{2k}\), whereas \(q^{-k}2^{\binom{n-k}2-\binom n2}=\exp(-nk\log 2/2+O(k\log n+k^2))\). The full-card contribution itself is \(\exp(-\Omega(n))\), since \(t_*\) is later than the generic center by a positive constant plus \(o(1)\).

When \(2\le k\le K\) and \(v\notin S\), use \(R_S\le h\binom nk3^m\). Relative to the dominant contribution the factor \(3^m\) cancels; per \(k\) the bound is
\[
n^{2k}q^{-(k-1)}2^{\binom{n-k}2-\binom{n-1}2}
=\exp(-\Omega(n(k-1))).
\]
Finally all nonempty \(S\) with \(s=|S|\le n-K-1\) contribute at most \(\binom ns q^s 2^{\binom{s}{2}}\) per size, by dropping \(M(S)\). Since \(t\) is eventually later than the typical center, this is at most \(\exp\{s[2\log n-(n-s)\log 2/2+O(1)]\}\), summing to \(o(1)\). This proves the asserted limit; a rare return with exactly one refreshed vertex has replaced the rare return with no refreshed vertex. No worst-case extremality is asserted.

## Exact replay

All 12,712 signed pairs in the listed near-card regimes are independently checked by degree-filtered bijection search against the ordered-component formula.


```js

function cards(n,k){
 const out=[];
 function go(S,i){
   if(S.length===n-k){out.push(S);return;}
   for(let j=i;j<=n-(n-k-S.length);j++)go([...S,j],j+1);
 }
 go([],0);return out;
}
const rows=[];
for(const m of [2,3,4]){
 const n=3*m+1,v=n-1;
 const a=(i,j)=>{
   if(i===v)return j%3===0;if(j===v)return i%3!==0;
   const u=Math.floor(i/3),w=Math.floor(j/3);
   return u===w?(j-i+3)%3===1:u<w;
 };
 function actual(S,T,rev){
   const signature=(L,i)=>L.reduce((a0,j)=>a0+Number(j!==i&&a(i,j)),0);
   const N=S.length;
   const B=S.map(i=>T.filter(j=>signature(S,i)===(rev?N-1-signature(T,j):signature(T,j))));
   const order=[...S.keys()].sort((i,j)=>B[i].length-B[j].length);
   let cnt=0;
   function go(depth,p){
     if(depth===N){cnt++;return;}
     const i=order[depth];
     for(const j of B[i]){
       if(p.includes(j))continue;
       if(p.every((y,h)=>(a(S[order[h]],S[i])!==rev)===a(y,j)))go(depth+1,[...p,j]);
     }
   }
   go(0,[]);return cnt;
 }
 function blocks(S){
   return Array.from({length:m},(_,i)=>S.filter(x=>x!==v&&Math.floor(x/3)===i))
     .flatMap(B=>B.length===3?[B]:B.length===2?(a(B[0],B[1])?B:[...B].reverse()).map(i=>[i]):B.length===1?[B]:[]);
 }
 function expect(S,T,rev){
   const x=S.includes(v), y=T.includes(v);
   if(x!==y || (x&&rev))return 0;
   const L=blocks(S),R=blocks(T);if(rev)R.reverse();
   if(L.length!==R.length||L.some((B,i)=>B.length!==R[i].length))return 0;
   if(x&&L.some((B,i)=>B.length===1&&a(v,B[0])!==a(v,R[i][0])))return 0;
   return x?1:3**L.filter(B=>B.length===3).length;
 }
 for(let k=0;k<=Math.min(2,m-2);k++){
   let count=0, nonzero=0;
   const F=cards(n,k);
   for(const S of F)for(const T of F)for(const rev of [false,true]){
     const e=expect(S,T,rev), b=actual(S,T,rev);
     if(e!==b)throw Error(JSON.stringify({S,T,rev,e,b}));
     count++;nonzero+=Number(e>0);
   }
   rows.push({n,k,count,nonzero});
 }
}
console.log(rows);

```
