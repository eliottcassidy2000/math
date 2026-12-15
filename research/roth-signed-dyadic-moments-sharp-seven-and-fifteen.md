# Opposite signs lower the dyadic moment thresholds from nine to seven and from seventeen to fifteen

**Exact local result.** Fix any list of signs \(\epsilon_i\in\{\pm1\}\) and let \(M_j=\sum_i\epsilon_i x_i^j\), with \(x_i\in\mathbb Z_2\). For any list using both signs, seven entries suffice to realize every triple \((M_1,M_2,M_3)=(Z,W,U)\) of common parity, and six never suffice. If the fourth moment is also prescribed modulo 16, fifteen entries suffice and fourteen never suffice, subject only to the same parity and \(M_4\equiv W-2(Z-U)\pmod8\). Both results use the original signs and three moving entries in a suitable seed. Opposite signs are weights in the moment sum, not a claim that the released Roth rows allow signed slip multiplicities.

This extends the unsigned [eight-slot table-free lift](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) and the [unsigned nine/seventeen thresholds](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md).

## A fixed parity assignment and its signed odd count

Prescribe the parity of each variable, with both parities present. Let \(o\) be the sum of the signs on the odd positions. For \(n\ge7\), a signed triple can be realized with precisely this parity assignment iff all three coordinates have parity \(o\) and
\[
o\equiv W-2(Z-U)\pmod8.
\]
Indeed let \(k=\sum_{x_i\equiv2(4)}\epsilon_i,\ l=\sum_{x_i\equiv3(4)}\epsilon_i\). Then \(W\equiv o+4k\pmod8\) and \(Z-U\equiv2k\pmod4\), proving necessity. For sufficiency take \(T=(W-2U+o)/4\bmod4\) and require \(l\equiv (U-o)/2\bmod2,\ k+l\equiv T\bmod4\). These ensure the three seed conditions \(Z_a\equiv Z\bmod4,\ U_a\equiv U\bmod4,\ W_a-2U_a\equiv W-2U\bmod16\), by the same calculation as in the unsigned case.

In a parity group of size \(g\), with \(q\) negative signs, a signed residue count takes every integer in \([-q,g-q]\). To see this, select membership in the bumped mod-4 class for positive positions and **nonmembership** for negative positions; the resulting ordinary count is the signed count plus \(q\). For an interior count and \(g\ge3\), some assignment splits the two mod-4 classes: there are at least three label choices in that binomial fiber and at most two leave the group unsplit. To satisfy both seed conditions, if a group has size at least five, choose the necessary parity on the other group first, then use the two possible interior residues modulo 4 of that parity on the large group. The other splits of \(n\ge7\) to consider are \(4+3\) and \(4+4\). Split the length-four group by choosing one interior count of the required parity. The other interval, of length at least three, contains both residues of its required parity, so it supplies the remaining bit. Thus at least three mod-4 classes occur in the seed.

For the lift write \(x_i=a_i+4t_i\). Normalize the target changes to \(\Delta Z/4,\Delta W/8,(2\Delta U-\Delta W)/16\). For each index the contribution is the sign times
\[
\left(t_i,\ a_i t_i+2t_i^2,\ \frac{3a_i^2-a_i}{2}t_i+(6a_i-1)t_i^2+8t_i^3\right).
\]
Vary three variables from three distinct residue classes of \(a\). Modulo 2 the weights disappear. The Jacobian columns are \((1,a_i,(3a_i^2-a_i)/2)\bmod2\) and are independent because the last two entries form three distinct points in the two-bit plane. The polynomial *values* on first bits instead add the first row to the third, so they too give a bijection. Solve the first bits and use the invertible Jacobian for each subsequent bit. This proves an exact lift, hence integer lifts at all finite precisions.

## Sharp widths

With \(q\) negative and \(p\) positive signs, the possible signed odd counts are every integer in \([-q,p]\). If both signs occur and \(n\ge3\), every count has a mixed parity assignment. The only potentially excluded counts are zero and \(p-q\), from the all-even and all-odd assignments. For zero choose one positive and one negative position odd; for \(p-q\) choose all positions odd except one of each sign. When these counts coincide, either construction works. In particular all eight residue classes occur already for seven entries. Any six entries, whatever their signs, have an interval of at most seven signed counts, so at least one residue is unavailable, and there are parity-compatible \((Z,W,U)\) requiring it.

Similarly \(x^4\bmod16\) is 1 for odd \(x\) and 0 for even \(x\), so the signed fourth moment fixes \(o\) modulo 16. With fifteen entries of both signs, every residue modulo 16 occurs in the interval and can be taken in a mixed assignment. Lifting while preserving that parity assignment keeps the prescribed fourth read unchanged. With fourteen entries at least one residue is unavailable even when the first three moments are chosen to be arithmetically compatible with that fourth read.

## Any bank of even-power reads at the count precision

The [unsigned higher-power bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baba0f36162ffb304899c723e9c5cf6bce5b53f9/notes/dyadic-moment-odd-count-higher-power-bank.md) likewise has an exact signed counterpart. For each even degree \(m\ge4\), set \(L_m=2^{v_2(m)+2}\). An even input contributes zero modulo \(L_m\), since \(m\ge v_2(m)+2\); an odd input contributes one, by starting with \(x^2\equiv1\bmod8\) and repeatedly squaring. Thus each signed higher read is the signed odd count modulo \(L_m\). For any nonempty bank the sharp uniform width with both signs is **\(L-1\)**, where \(L=\max L_m\): the interval then has exactly \(L\) consecutive counts, every one with mixed parity assignments, and a narrower interval necessarily misses a required residue. Compatibility means all the higher residues come from one class modulo \(L\) with the stated residue modulo 8. This does not control any full higher moment.

The [marked outer carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ec6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md) likewise distinguishes taking a signed contrast after evaluation from realizing one shared input packet. The signed model also continues the [staircase signed-moment comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/82faf2cd2c9f6f095e485618f46b0930714f096e/concepts/staircase-parity-and-signed-moments/README.md). Neither proves the signed packets are legal terminal inputs. The replay covers all six mixed sign counts at width seven and all parity-compatible target triples modulo eight, lifting their chosen integer representatives modulo 16 (768 cases).

```js
const mod=(x,m)=>(x%m+m)%m;
function findSeed(sign,o,Z,W,U){
  const N=sign.length;
  const T=mod((W-2*U+o)/4,4), ell=mod((U-o)/2,2);
  for(let j=0;j<4**N;j++){
    let v=j,K=0,L=0,O=0,mask=0, r=[];
    for(let i=0;i<N;i++){
      const a=v%4;v=(v-a)/4;r.push(a);mask|=1<<a;
      if(a&1)O+=sign[i];
      if(a===2)K+=sign[i];
      if(a===3)L+=sign[i];
    }
    if(O===o && mod(L,2)===ell && mod(K+L,4)===T &&
      [3,5,6,9,10,12].every(b=>b!==mask) && (mask&(mask-1)) && (mask&5) && (mask&10))
      return r;
  }
  return null;
}
function F(sign,a,t){
  let R=[0,0,0];
  a.forEach((x,i)=>{
    const s=t[i], b=sign[i];
    R[0]+=b*s; R[1]+=b*(x*s+2*s*s);
    R[2]+=b*((3*x*x-x)/2*s+(6*x-1)*s*s+8*s*s*s);
  });
  return R;
}
function moments(s,a){return [1,2,3].map(j=>a.reduce((v,x,i)=>v+s[i]*x**j,0));}
let checks=0;
for(let q=1;q<7;q++){
  const signs=Array.from({length:7},(_,i)=>i<q?-1:1);
  for(let Z=0;Z<8;Z++)for(let W=0;W<8;W++)for(let U=0;U<8;U++){
    if(!(Z%2===W%2 && W%2===U%2))continue;
    const o=mod(W-2*(Z-U)+q,8)-q, a=findSeed(signs,o,Z,W,U);
    if(!a)throw Error('missing seed');
    const [z,w,u]=moments(signs,a);
    const d=[(Z-z)/4,(W-w)/8,((U-u)/4-(W-w)/8)/2];
    if(!d.every(Number.isInteger))throw Error('bad targets');
    const inds=[...new Set(a)].slice(0,3).map(r=>a.indexOf(r));
    let t=a.map(()=>0);
    for(const step of [1,2,4]){
      const c=t;let found=false;
      for(let bits=0;bits<8;bits++){
        const guess=c.slice(); inds.forEach((idx,i)=>guess[idx]+=step*((bits>>i)&1));
        if(F(signs,a,guess).every((x,i)=>mod(x-d[i],2*step)===0)){
          if(found)throw Error('nonunique lift');
          found=true;t=guess;
        }
      }
      if(!found)throw Error('no lift');
    }
    if(moments(signs,a.map((x,i)=>x+4*t[i])).some((x,i)=>mod(x-[Z,W,U][i],16)!==0))
      throw Error('failed check');
    checks++;
  }
}
console.log(checks);
```
