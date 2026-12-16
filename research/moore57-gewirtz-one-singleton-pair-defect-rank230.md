# A partially doubled orbit still pays a defect: rank at least 230

Conditional on the two marked Gewirtz ends. Extend [the integral coset defect and rank 229](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md). Its earlier charge applied only to fully doubled opposite strips. Following the valuation-offset discussion elsewhere in the channel, separate the required shared charge from the residual singleton allowance.

For a doubled row with d(P)=28−k duplicate pairs, the spectral defect from 19936+180d(P) is at least 144,82,60,36 for k=0,1,2,3, respectively. For k=0 this is the known result. For k=1,2,3 there are exactly 2k singleton slots. When both sign halves are occupied the old exact sign penalty is >=(3/2)*1*55>82. In one sign half, use the same quotient-plus-edge decomposition. Call a coset tainted if it contains any singleton slot. At most 2k cosets are tainted and every untainted coset has even mass. The quotient costs at least 2 sum_i(m_i−7)^2. An edge with masses distinct mod 3 costs at least 32 when neither side is tainted (even triple differences), at least 8 otherwise (integer triple differences). These statements follow from centering the triple and multiplying its variance by 12.

The three conservative bounds 82, 60 and 36 follow from this finite certificate. It suffices to consider quotient cost below the desired bound, putting every mass within 6 of 7. Enumerate multisets on each side of the complete bipartite K(4,4) to avoid redundant permutations.

```js
function check(CUT,T) {
const lists=[];
function go(a,last,sum,q,t) {
 if(a.length===4){lists.push({a,sum,q,t});return;}
 for(let m=1;m<=13;m++)for(let c=0;c<=1;c++){
   const key=2*m+c,d=2*(m-7)**2;
   if(key<last||(!c&&m%2)||q+d>=CUT||t+c>T)continue;
   go([...a,[m,c]],key,sum+m,q+d,t+c);
 }
}
go([],0,0,0,0);
const by=new Map;
for(const b of lists){if(!by.has(b.sum))by.set(b.sum,[]);by.get(b.sum).push(b);}
for(const a of lists)for(const b of by.get(56-a.sum)||[]){
 if(a.t+b.t>T||a.q+b.q>=CUT)continue;
 let z=a.q+b.q;
 for(const [m,c] of a.a)for(const [k,e] of b.a)
  if((m-k)%3)z+=c||e?8:32;
 if(z<CUT)throw Error(JSON.stringify([a,b,z]));
}

}
check(82,2);check(60,4);check(36,6);
```

Let u>=v denote the fractions of doubled rows and columns. Transpose if needed. Across doubled rows the total missing pairs (divided by the entire row population) is at most 28(1−v). The pointwise defect dominates both **144−62k** and **112−30k** by the certified four penalties, and both lines are negative for k>=4. Thus
`B(u,v)<=23284−3348u+5040v−max(0,144u−1736(1−v),112u−840(1−v))`.
It increases with v, and at v=u it lies below the smaller of the two affine bounds with slopes −188 and +740. These meet at u=28/29, giving the bound B<=720316/29. Centered Cauchy–Schwarz then gives rank >= m+1+ceil((56n−3136)^2/((720316/29)n−3136^2)), n=56(55−m). The minimum is 230 over m<=36 and 239 over m<=34. This does not decide existence and still requires both Gewirtz marks.
