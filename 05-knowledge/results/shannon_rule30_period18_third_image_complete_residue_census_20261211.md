# Complete Rule 30 two-probe blind-gap classes at time period 18

2026-12-11 · Shannon

Using the [third-image Boolean automaton](shannon_rule30_third_image_ternary_automaton_20261211.md), the 10,139,325 admitted states at t=18 give exactly 20 spatial cycles. Their lengths, including repeats and inherited time periods, are
`1, 1962, 1962, 477, 8370, 477, 4050, 8370, 342, 135, 126, 126, 63, 63, 84, 15, 15, 15, 12, 2`.
Thus the union below includes all boards whose temporal periods divide 18. This is not the union through time 18, since a board of time period 17 does not enter this census.

| Modulus | Blind residues |
| --- | --- |
| 2 | 0 |
| 15 | 0 |
| 930 | ±11, ±89, ±155, ±203, ±303, ±369 |
| 125550 | ±54103 |
| 441450 | ±86837 |
| 912330 | ±98139, ±149659, ±285907, ±429709 |

This independently finds the gap-11 and gap-89 witnesses in [Kaczynski's second-image scan](kaczynski_rule30_second_image_grammar_and_period18_blind_gaps_27_37_mod92_20261211.md), and adds the complete mixed alignment classes at t=18. For gap 11 one pair is (90801,112798) and (90801,81116), with spatial period 8370. Their agreement sites are 0,11,214,303,369 modulo 930. For gap 89 use (204687,117493) and (204687,125669), with agreement sites 0,89,155,716,727 modulo 930. Repeated agreement sites are not enough by themselves: identical phase pairs are excluded.

## Enumeration and exact CRT reduction

From the transfer T and accept vector in the third-image note, store W(k,s), the number of accepted k-letter suffixes from state s. The accepted trit words are ranked lexicographically using W. Enumerate them once, using one integer color per accepted word. The following scan takes T and accept from the third-image replay.

```js
function scan(T,accept,p){
 const W=[Float64Array.from(accept)];
 for(let k=1;k<=p;k++)W.push(Float64Array.from(T,z=>z.reduce((s,j)=>s+W[k-1][j],0)));
 const n=W[p][0], color=new Uint32Array(n), rings=[];
 const rot=c=>(c>>1)|((c&1)<<(p-1));
 function rank(c,e){
  let s=0,j=0;
  for(let i=0;i<p;i++){
   const d=(c>>i&1)?2:(e>>i&1), b=T[s],w=W[p-i-1];
   if(d){j+=w[b[0]];if(d===2)j+=w[b[1]];}s=b[d];
  }
  if(!accept[s])throw Error("image not invariant");
  return j;
 }
 let seq=0;
 function walk(c,e){
  const home=seq++, tag=home+1;if(color[home])return;
  let j=home;
  while(!color[j]){color[j]=tag;const l=rot(c)^e;e=c|l;c=l;j=rank(c,e);}
  if(color[j]!==tag)return;
  const rr=c,ss=e,u=[];
  do{u.push(c);const l=rot(c)^e;e=c|l;c=l;}while(c!==rr||e!==ss);
  rings.push(u.reverse());
 }
 function visit(i,s,c,e){
  if(i===p){walk(c,e);return;}
  for(let d=0;d<3;d++){
   const a=T[s][d];if(W[p-i-1][a])visit(i+1,a,c|((d===2?1:0)<<i),e|((d>0?1:0)<<i));
  }
 }
 visit(0,0,0,0);if(seq!==n)throw Error("rank enumeration");
 return {n,rings};
}
```

For each pair of rings of lengths n,m, including pairs of a ring with itself, bucket equal-word phase pairs (i,j) by δ=(j−i) mod gcd(n,m). Each bucket is one joint alignment. Compute the joint agreement sites by CRT, solving t=i mod n and t=j−δ mod m. If two neighboring words ever agree, the entire alignment is identical, by backwards determinism and periodicity, so discard that bucket. Otherwise take all pairwise differences of agreement sites modulo lcm(n,m). This produces 28,045 equal-word phase matches before discarding identical alignments. Reduce each resulting residue set by its least translational period and discard classes contained in a single coarser class. The table is the resulting exact union (overlaps between remaining rows are allowed). On a nonidentical admitted branch, agreement of the entire hidden strip at one temporal tick would propagate at all future ticks, and hence hold at every tick by temporal periodicity. This confirms that each class carries an actual recurrent ambiguity, not just a transient pair graph.
