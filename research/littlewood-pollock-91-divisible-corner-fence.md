# The exact 91-divisible corner fence in the split-center Pollock chart

Combine the [mixed 7-by-13 norm condition](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md) and [the distinct-term integer corner](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md). The question here is the largest norm divisible by 91 admitting a quartet of distinct nonzero tetrahedral terms, *not* whether every represented norm below that maximum works.

For each center residue r modulo 91, let (s,k) be obtained by minimizing s=u+9v and then maximizing k=u²+3v² over integers u,v≥2, u≠v, u≡v mod 2, subject to 28r²−2rs+k≡0 mod 91. For every a≥69, the exact maximum is 28a²−2as+k with r=a mod 91. The uniform starting point 69 is sharp: a=68 prefers (52,2), giving 122668 instead of 122304. The unconstrained linear price is 44. With the divisibility mark the linear price ranges from 44 to 112, with price 112 on exactly 14 residues. For instance at r=0 the corner changes from (4,2) to (38,2), and the norm is 28a²−112a+1456.

## Proof and finite replay

Use signs to take x,y≥0 and set u=a−x and v=3a−y. The four shifted indices are u,2a−u,v,6a−v. Thus every valid packet satisfies the replay's residue constraints, with u≤a and v≤3a. Its deficit is 2as−k≥as because u²≤au and 3v²≤9av. A chosen minimal-s packet has deficit ≤2as₀, so any competitor able to improve it has s<2s₀ (at equality its positive k₀ still wins). This reduces the proof to a finite list that does not grow with a. All selected pairs have u≤38, v≤6; thus for a≥69 they give four distinct entries. On the finite competitor list every crossing in a is at most 93. Check the values 69 through 92 directly, and also the exception at 68. Exact integer replay:

```js
function* candidates(r,s) {
  for(let v=2;9*v+2<=s;v++){
    const u=s-9*v,k=u*u+3*v*v;
    if(u!==v&&(u-v)%2===0&&(28*r*r-2*r*s+k)%91===0)yield {u,v,s,k};
  }
}
const table=[];
for(let r=0;r<91;r++){
  let b;
  for(let s=1;s<=56&&!b;s++)for(const j of candidates(r,s))
    if(!b||j.k>b.k)b=j;
  if(!b||b.u>38||b.v>6)throw Error(r);
  table.push(b);
  for(let s=b.s+1;s<2*b.s;s++)for(const j of candidates(r,s))
    if(j.k-b.k>186*(j.s-b.s))throw Error([r,j]);
}
if(table.filter(j=>j.s===56).length!==14 ||
   table.filter(j=>j.s===22).length!==2 ||
   Math.min(...table.map(j=>j.s))!==22)throw Error("price");
for(let a=68;a<93;a++){
  const b=table[a%91], predicted=28*a*a-2*a*b.s+b.k;
  let best=-1;
  for(let u=2;u<=a;u++)for(let v=2;v<=3*a;v++){
    if((u-v)%2 || new Set([u,2*a-u,v,6*a-v]).size<4)continue;
    const q=28*a*a-2*a*(u+9*v)+u*u+3*v*v;
    if(q%91===0)best=Math.max(best,q);
  }
  if(a===68 ? (best!==122668||predicted!==122304) : best!==predicted)
    throw Error([a,best,predicted]);
}
```

The reduction applies to any fixed modulus once each residue has one eligible pair: the extremal corner has an eventually affine deficit on each residue, by a finite comparison of affine lines. It does not solve the angular allocation problem or the global Pollock conjecture.
