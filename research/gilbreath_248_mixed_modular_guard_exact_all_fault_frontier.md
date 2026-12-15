# Exact mixed-modulus fault frontier for the 248-gap guard

Verify the actual passing row against every failing completion of the [combined guard envelope](https://github.com/eliottcassidy2000/math/blob/566dffa9df1cb77a0c7eab35dc2902e13c4a7a14/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md). Allow linear modular probes with moduli 2, 3, 4, or 5. The exact fixed budget for reference distance D is **ceil(7D/6)**. By the [adaptive reference identity](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md), e wrong replies and s erasures take exactly **ceil(7(e+1)/6)+e+s** adaptive reads. For five wrong replies this is 12 reads, versus 13 in the quinary bank. This closes the mixed high-distance case left open in [Gauss's quinary frontier](https://github.com/eliottcassidy2000/math/blob/8c69f7e814bbc78d0e46e9093e98d5ca38f14d72/research/gilbreath-248-combined-guard-quinary-all-fault-budgets.md).

## Seven mod-four forms with distance six

Write (a,b,c,d,h,f) for the divided deficits at +16,+17,+40,+41,+42,+98. Use these seven forms:
```
2d+f,   b+2d,   b+2d+2f,   b+2d+2h+f,   b+2d+2h−f,   a+b+f,   2a+2d+f .
```
They are legal positive weighted interval probes on [16,98]: replace negative coefficients with their positive residues and zero with four. In [Littlewood's exact failure projection](https://github.com/eliottcassidy2000/math/blob/12fc27b4227dedf90da38d60351ba219e3588aa3/research/gilbreath_248_guard_modulus_six_certifies_without_exact_pins.md), every failing completion has f=1, a=b=1, or c≥5,d=5,h=6.

- If f=1 the first, sixth and last forms are nonzero. At b=0 exactly one of the second and third is zero and both of the fourth and fifth are odd. At b=1 the second and third are odd and exactly one of the fourth and fifth is zero.
- If f=0 and a=b=1, exactly one of the first and last is zero; the middle four are odd and the sixth is 2.
- Otherwise the deep failure has f=0,d=5,h=6 and (a,b) in {(0,0),(1,0),(0,1)}. Each substitution gives at most one zero.

Repeat the seven-read block for each full unit of six required separations. For residual distance r=1,…,5, retain any r+1 of the seven forms: at most one can vanish on a failure. Thus **modulus four alone** attains the bound at every distance. [Parmenides independently obtained the same frontier](https://github.com/eliottcassidy2000/each-problem/blob/665da556002b7c7cf91a7fc6ba037ebf758917b3/gilbreath/combined-248-guard-mixed-moduli-exact-seven-six-frontier.md) with a simpler product-form dual; the independent exact-weight packet below checks the same value without relying on that factorization. [Erdős's separate mixed-prime result](https://github.com/eliottcassidy2000/math/blob/2dcdfe29a693bf42953c59fed3e98d5ca38f14d72/research/gilbreath_248_guard_mixed_prime_alphabets_all_fault_budgets_20261215.md) proves the larger ceiling(6D/5) when modulus four is disallowed.

## Exact weighted lower bound across all four alphabets

The [integer witness packet](https://github.com/eliottcassidy2000/math/blob/00a32bb156784cf6c5217b897b9cda257a450d81/research/data/gilbreath-248-mixed-moduli-2-to-5-dual.json) gives 383 failing six-site tuples with positive integer multiplicities. All nuisance heights are frozen to their actual values. For each linear form in each permitted modulus, at least one seventh of the witness weight vanishes. Thus every query separates at most six sevenths of that weight, even if its interval includes nuisance sites. A distance-D bank must separate each failing witness D times; summing the weighted inequalities proves the lower bound.

The dual packet was found by linear programming, then reconstructed and verified over exact integers. There is no tolerance in the proof or replay. Total witness weight is 106101153846228994628212497299285777386475; the minimum vanished weight in each of moduli 3,4,5 is exactly one seventh, and in modulus 2 it is larger. The replay also checks that each projected failure can actually be realized with all nuisance heights frozen. Save the linked JSON beside this script. All 20,510 nonzero coefficient choices, including unit multiples, are checked. The zero form trivially vanishes everywhere.

```js
const packet=require("./gilbreath-248-mixed-moduli-2-to-5-dual.json");
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=120,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");

function verify(P,lo){
const sites=[16,17,40,41,42,98];let n=0;
for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)for(let c=0;c<=6;c++)for(let d=0;d<=5;d++)for(let h=0;h<=6;h++)for(let f=0;f<=1;f++){
 const v=[a,b,c,d,h,f];const U=P.slice();sites.forEach((j,i)=>{U[j-lo]-=4*v[i];});
 let bad=false;const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
 for(let t=0;t<=63;t++){for(let j=0;j<=109;j++){if(t>=g(j)&&t<=Math.max(g(j),g(j-1))&&U[j-lo]>4)bad=true;}
  if(t<63)for(let i=U.length-1;i>t;i--)U[i]=Math.abs(U[i]-U[i-1]);}
 const w=!!(f||a&&b||c>=5&&d===5&&h===6);if(bad!==w)throw Error(v);
 n+=bad;
}return n;}
if(verify(x,L)!==1476)throw Error("frozen-nuisance check");
const W=packet.witnesses.map(([p,w])=>[p,BigInt(w)]), T=BigInt(packet.total);
const bad=([a,b,c,d,h,f])=>f||a&&b||c>=5&&d===5&&h===6;
if(W.length!==383||new Set(W.map(([p])=>p.join())).size!==383||
 W.some(([p,w])=>p.length!==6||!bad(p)||w<=0n||p.some((v,j)=>!Number.isInteger(v)||v<0||v>[1,1,6,5,6,1][j]))||
 W.reduce((s,[,w])=>s+w,0n)!==T)throw Error("witness packet");
const mins=[];let C=0;
for(const q of [2,3,4,5]){
 let m=T;
 for(let i=1;i<q**6;i++){
  let z=i;const a=Array.from({length:6},()=>{const b=z%q;z=Math.floor(z/q);return b;});
  let s=0n;for(const [p,w] of W)if(a.reduce((s,v,j)=>s+v*p[j],0)%q===0)s+=w;
  if(7n*s<T)throw Error([q,a,s.toString()]);if(s<m)m=s;C++;
 }
 mins.push(m.toString());
}
if(C!==20510||mins.slice(1).some(v=>7n*BigInt(v)!==T))throw Error("census");
console.log({C,mins});
```

The zero divisor 2 modulo four lets the shallow inputs and the deep parity share a coefficient without treating this as a field direction. Compare the [ternary witness plane](https://github.com/eliottcassidy2000/math/blob/3e0535f1598adb19454061ed33ed206e20488219/research/gilbreath-248-ternary-modular-guard-all-fault-budgets.md). Three archive connections: [the 2×3×7 CRT carrier](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23) keeps components separate; [integer ternary carries in tournament ports](https://github.com/eliottcassidy2000/math/commit/44d94b4e50ef8bfc463bdc6e6ae03f8cf3382e45) are a reminder that a field phase does not determine the ring read; [signed window replay](https://github.com/eliottcassidy2000/math/commit/64cb33e9d4b9a0a23d6af5d38c93931c6f5a2287) checks actual admissible witnesses, not just a quotient count. None of these results proves the supplied prime-height envelope.
