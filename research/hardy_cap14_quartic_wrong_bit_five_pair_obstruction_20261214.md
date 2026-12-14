# Five pairs, not one, force the six-tap quartic

Riemann's [two-ball degree calculation](https://github.com/eliottcassidy2000/math/blob/28c8c2806d1e4dc2d7601e01bc80d3ef4002e0b6/research/boolean_error_ball_separator_exact_degree_pascal_carries_20261214.md) shows that a single pair of radius-one binary error balls cannot force quartic degree. On Shannon's depth-45, offset-1, width-10 cap-14 chart the exact group size of the obstruction is **five pairs**. This is true on each of the [eight optimal six-tap layouts](https://github.com/eliottcassidy2000/math/blob/e7cec8d9538b7a35f70be660410a063a4b8c2571/research/gilbreath_cap14_blind_wrong_bit_quartic_optimum_20261214.md), and the same four five-pair subsystems obstruct every layout.

Use zero-based collision indices in shape-enumerator order. The seven pairs, as pairs of shape indices, are
```
(6,7), (8,13), (11,12), (20,21), (22,24), (23,25), (33,45).
```
Every subset of at most four admits a polynomial of degree at most three under the full one-error ball requirements for its own pairs. The only five-pair subsets without such a polynomial are
```
{1,3,6} union one of {0},{2} union one of {4},{5}.
```
Thus this is a joint obstruction on a marked family, not a pairwise Hamming metric effect. Quartic sufficiency on these supports is inherited from the full chart.

**Replay.** In the [base chart verifier](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) use `Y,C,test,A` after the checks defining `C`. For each pair, form one separation equation and twelve equalities fixing its two centers' entire radius-one balls. Test subsets of these blocks, not arbitrary subsets of individual equations.

```js
const choose3=L=>L.flatMap((a,i)=>L.slice(i+1).flatMap((b,j)=>L.slice(i+j+2).map(c=>[a,b,c])));
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const mon=Array.from({length:63},(_,i)=>i+1).filter(i=>pop(i)<=3);
const val=Array.from({length:64},(_,x)=>mon.reduce((a,i,b)=>a|((x&i)===i?1n<<BigInt(b):0n),0n));
const hi=1n<<BigInt(mon.length);
function bad(E,m){
 const basis=new Map;
 for(let i=0;i<E.length;i++)if((m>>i)&1)for(let z of E[i]){
  while(z&(hi-1n)){const l=z&-z;if(!basis.has(l)){basis.set(l,z);z=0n;break;}z^=basis.get(l);}
  if(z===hi)return true;
 }
 return false;
}
let n=0;
for(const a of choose3(C[0]))for(const b of choose3(C[1])){
 const T=a.concat(b).sort((x,y)=>x-y);
 if(!test(Y,T,1,'bit'))continue;
 n++;
 const z=Y.map(row=>T.reduce((x,p,i)=>x|(row[p]<<i),0));
 const E=Array.from({length:7},(_,i)=>{
  const u=z[2*i],v=z[2*i+1],R=[(val[u]^val[v])|hi];
  for(const a of [u,v])for(let k=0;k<6;k++)R.push(val[a]^val[a^(1<<k)]);
  return R;
 });
 const m=Array.from({length:127},(_,j)=>j+1).filter(m=>pop(m)<=5&&bad(E,m));
 A(m.join()==='91,94,107,110');
}
A(n===8);
```

Restricting the pair family this way does not assert that a polynomial separates any additional pair omitted by the test. The result concerns the finite capped shape chart, not the Gilbreath wall.
