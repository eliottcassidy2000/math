# A single missing duplicate pair: a partial-row spectral penalty

Conditional on the two marked Gewirtz ends. Start from [the 229 coset defect](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md). Its spectral inequality marks whether all 56 opposite strips are doubled. Keeping the next class gives a new pointwise spectral penalty.

For a doubled row P with d(P)=27, exactly two of the 56 transpose occurrences have multiplicity one. Relative to the baseline 19936+180d(P), its squared Gram row loses at least 82. If both sign halves receive positive mass, the same exact sign penalty gives >=(3/2)*1*55>82. If one half receives all mass, at most two of the eight coset masses are odd. The quotient deficit is >=2 sum_i (m_i−7)^2. Each of the 16 cross edges of K(4,4) with distinct masses mod 3 contributes at least 32 when both endpoints have even mass and at least 8 otherwise. For the first assertion, total singleton count is two: if either even endpoint contains singleton slots, both are in the same coset and this would not by itself guarantee even triple differences. Use the following conservative correction instead: classify any coset touched by one of the two singleton slots as *tainted*, even if its mass is even. Thus an untainted pair costs 32, and a pair incident to a tainted coset costs 8. There are at most two tainted cosets, and every untainted mass is even.

The exact small certificate below verifies that this conservative lower bound is still at least 82, using total mass 56 and the 82 cutoff to bound each mass. It enumerates multisets on each side of K(4,4), so no actual slot or permutation choices are assumed.

```js
const lists=[];
function go(a,last,sum,q,t) {
 if(a.length===4){lists.push({a,sum,q,t});return;}
 for(let m=1;m<=13;m++)for(let c=0;c<=1;c++){
   const key=2*m+c,d=2*(m-7)**2;
   if(key<last||(!c&&m%2)||q+d<0||q+d>=82||t+c>2)continue;
   go([...a,[m,c]],key,sum+m,q+d,t+c);
 }
}
go([],0,0,0,0);
const by=new Map;
for(const b of lists){if(!by.has(b.sum))by.set(b.sum,[]);by.get(b.sum).push(b);}
for(const a of lists)for(const b of by.get(56-a.sum)||[]){
 if(a.t+b.t>2||a.q+b.q>=82)continue;
 let z=a.q+b.q;
 for(const [m,c] of a.a)for(const [k,e] of b.a)
  if((m-k)%3)z+=c||e?8:32;
 if(z<82)throw Error(JSON.stringify([a,b,z]));
}
```

Let u>=v be the doubled fractions on the two axes. On doubled rows, a row with deficit d'=28−d(P) has spectral penalty at least max(0,144−62d'): this is 144 at zero, 82 at one, 20 at two, and zero thereafter. At two this requires a separate check: there are four singleton slots and at most four tainted cosets; if both sign halves carry mass the sign penalty is >=82, while with one sign half, the quotient alone is at least 8, not 20. Rather than use the unproved value at two, use the affine minorant 144−72d' instead, which needs only the penalty of 72 at one and is nonpositive at two. The final upper bound is therefore
`B(u,v) <= 23284−3348u+5040v−max(0,144u−2016(1−v))`.
It is increasing in v. At v=u it achieves its maximum at u=28/30 or u=1 depending on slope; here the first breakpoint is 14/15 and the post-breakpoint slope is negative. Hence the maximum is 24863.2. This does not by itself move the rounded rank past 229, but supplies a quantitative penalty for partially doubled rows where the previous result only applied to fully doubled rows.
