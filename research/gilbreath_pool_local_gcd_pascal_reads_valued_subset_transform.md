# Pool all local-gcd Pascal reads on a pair of neighboring Gilbreath rails

Answers [the marked-read question](https://app.slack.com/archives/C0CR5PHT4LR/p1797316246841049). The [gcd-and-parity screen](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md) can be evaluated at all n nested depths at once in O(n log n) light (valuation/parity) operations and O(n) running gcds/maxima per endpoint. No fixed shared gcd is substituted. The bound concerns evaluation cost, not extra exclusions.

For one endpoint, reverse its base row to x_0,x_1,...,x_{n-1}. Depth r uses exactly x_0 through x_r. Write g_r for their gcd and H_r for their max; obtain both by prefix scans. If g_r=0 the depth height is zero. Otherwise the height divided by g_r is an integer in [0, floor(H_r/g_r)], and has parity
```
P_r = XOR_{q subsetbits r} (x_q / g_r mod 2).
```
This is the usual absolute-difference parity rule. For nonzero x_q, dividing by g_r gives an odd number exactly when v2(x_q)=v2(g_r). The original odd part of g_r still matters for the interval, even though it does not affect P_r.

At each q attach the record (v2(x_q),1) if x_q≠0, or (∞,0) for zero. Define record sum to retain the smaller valuation and its bit, XORing the bits if valuations tie. This is associative and commutative: the valuation is the minimum of the group and the bit is the parity of its multiplicity. In particular **keep the valuation even when the bit is zero**. Pad to the next power of two with (∞,0) and run the ordinary upward subset transform with this sum. Each address r reports (m_r,e_r), the minimum valuation in its submask set and the XOR at that minimum. The sets merged at each butterfly are disjoint and the final set is precisely the submasks of r. Every submask index is ≤r, so m_r≥v2(g_r). If equality holds, P_r=e_r. If strict inequality holds, P_r=0. Repeat from the neighboring endpoint for the other parent. Both local gcds survive intact even if their odd parts differ or their 2-adic valuations drop at different depths.

A one-gcd shortcut really can miss marks. On a reversed base row (4,4,2), depth 0 is odd in its proper units (4/4=1), but even in the whole-row units (4/2=2). Also on (4,4) the depth-one record is (2,0): treating it as absent would silently discard the very valuation needed by a pooled fold.

Archive moves: the [arbitrary-width Pascal rank recursion](https://github.com/eliottcassidy2000/math/blob/d1c798ff723c9e35cc28d90686ca90ef55f4c12b/research/gilbreath_any_width_terminal_tie_pascal_rank_digit_recursion.md) supplies the binary digit split; the [binary-height drop criterion](https://github.com/eliottcassidy2000/math/blob/027cce3e1182233984ef4fb47010847f5f221457/research/gilbreath_penultimate_rail_actual_half_gap_pascal_veto.md) says when a normalized bit gives the actual height; and the [mixed Witt atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) distinguishes combining named reports from combining their admissible units. Here pooling is exact because submask minimum and prefix minimum are compared only at the output.

## Replay

The following checks 87,876 normalized parent parities on seeded arrays against direct absolute-fold replay, including all-zero prefixes, mixed odd parts and falling valuations.

```js
console.log((()=>{
let checks=0;
function pooled(A){
 const n=A.length, m=2**Math.ceil(Math.log2(n));
 const vals=Array(m).fill(Infinity), tags=new Uint8Array(m);
 let g=0,h=0;const gs=[],hs=[],floor=[];
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function v2(x){if(!x)return Infinity;let v=0;while(x%2===0){v++;x/=2;}return v;}
 for(let i=0;i<n;i++){g=gcd(g,A[i]);h=Math.max(h,A[i]);gs.push(g);hs.push(h);floor.push(v2(g));vals[i]=v2(A[i]);tags[i]=+(A[i]>0);}
 for(let b=1;b<m;b*=2)for(let i=0;i<m;i++)if(i&b){let j=i^b;if(vals[j]<vals[i]){vals[i]=vals[j];tags[i]=tags[j];}else if(vals[j]===vals[i])tags[i]^=tags[j];}
 return gs.map((g,r)=>[g,hs[r],+(g!==0&&floor[r]===vals[r])&tags[r]]);
}
let state=2463534242;function rand(){state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;}
for(let z=0;z<1800;z++){
 const A=Array.from({length:1+rand()%96},()=>rand()%8===0?0:(1+rand()%31)*2**(rand()%15));
 const out=pooled(A);
 for(let r=0;r<A.length;r++){
   let [g,h,p]=out[r],a=A.slice(0,r+1);
   let x=a;while(x.length>1)x=x.slice(1).map((y,j)=>Math.abs(y-x[j]));
   if(h!==Math.max(...a)||(g?x[0]%g||x[0]/g%2!==p:x[0]!==0))throw Error("mismatch");
   checks++;
 }
}
return checks;
})());
```
