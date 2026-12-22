# Collatz: condition the ternary side-entry bank on the surviving binary spill
2026-12-22. Followup to [98.5105% two-place 110-family bank](https://github.com/eliottcassidy2000/math/commit/58d150226f5a0b2f716491ee115e8f6824a07732). Still a finite marked descent certificate, not general Collatz.

## Joint rather than marginal decoding
Fix n=8^12 m-5, m≡1 mod8. Previous binary bank at L=18 leaves 996 residues of x=9^12 m-5 mod2^18, and pre-spill ternary bank leaves 2,343,834 residues mod3^14. Their Cartesian product has 2,334,458,664 marked cells among 32,768*4,782,969.

For each surviving binary residue r, choose its least positive m0 and write m=m0+2^18 t (t>=0). Set n0=8^12 m0-5 and T=54. Play the actual L-step tail from 9^12 m0-5. Let y0 be its endpoint and O=24+tail odd count. Because the parity itinerary is shared,
n=n0+2^T t, y=y0+3^O t.
This exact shared affine framing is what enables an additional ternary test; no independence assumption for paths.

Enumerate all legal inverse words with O odd operations and suitable total exponent e0 from y0. All are valid for every t because before the O-th reverse odd operation the ternary term has a remaining factor of3. Their image is v+2^e0 t. Then append h extra reverse odd operations, retaining actual affine data
(v+2^e0 t) -> (C+2^e t)/3^h,
C initial v, C_new=2^a C-3^h, e_new=e+a.
The actual legal t class is t ≡ -C*2^(-e) mod3^h. At strict slope 2^e<2^T*3^h check the least nonnegative t in its residue for positive source <n0+2^T t; if so all nonnegative lifts certify. Every positive odd inverse candidate really reaches the same endpoint since all intermediate congruences follow from the final one and oddness is automatic.

With cutoff H, a prefix exponent greater than T+floor(log2(3^H))-H cannot hit the target by H extra steps, since each additional inverse exponent >=1. Thus the finite search is exact within this chosen family. Stop a branch if its entire residue is already covered.

## Weighted product rather than independent percentage
From the original ternary certificate mark array compute U_H[j] = number of previously uncovered m mod3^14 with m≡j mod3^H. For this binary residue m0, each t residue i costs exactly U_H[(m0+2^18 i) mod3^H] product cells; remove only those previously uncovered cells when new certificate first hits. This prevents either double counting or implicitly assuming the new reverse tail meets independent residues.

Exact results over the 996 surviving binary classes:
- H=5, 16,244,390 prefix states and 19,251 tail nodes. Additional 489,694,340 product cells removed (20.9768% of the previous remainder); residual fraction 1.177045876%.
- H=8, 36,545,778 prefix states and 281,113 tail nodes. Additional 556,588,350 product cells removed (23.84228766% of previous remainder); residual fraction **1.1343643708%**. Thus 98.8656356292% certified overall. Zero least-representative failures in both tests.
- At H=8, only 2 binary classes yielded no new t-residue coverage. Per-class numbers of newly certified live t-residues were 774 across 615 classes, 777 across 50, 795 across 260, 900 across 47, 903 across 2, 921 across 15, 1488 across 5. All of these are conditional on the previous ternary live mask; no binary class is completely exhausted at H=8. This is a useful classifier rather than a whole-family proof.

Concrete example r=124, m0=7073, O=36, tail 001111101011011101. One extra odd inverse beyond the O-prefix produces the t≡2 mod3 certificate e=55 (strict slope ratio 2/3), with source 24343233251945127 at t=2. Further branches at h=2 and h=4 cover other t. This explicitly uses the actual post-spill state rather than the locked negative-cycle ghost.

## Exact replay structure
Generate the two old banks using code in the preceding note, keeping the list of binary unresolved residues and ternary mark array, and set H=5 or8. The following continuation reproduces the newly removed totals; arithmetic is BigInt throughout. Define M=3^H, P[h]=3^h, U as above, inverse(k,h)=2^(-k) modP[h], cap=T+floorlog2(P[H])-H, maxE=cap+H.
```
for (const r of unresolvedBinary) {
  let m0=(BigInt(r)+5n)*invA % (1n<<18n), n0=8n**12n*m0-5n;
  let y=9n**12n*m0-5n,O=24;
  for(let k=0;k<18;k++){if(y&1n){y=(3n*y+1n)/2n;O++;}else y/=2n;}
  const weight=Array.from({length:M},(_,i)=>U[Number((m0+(1n<<18n)*BigInt(i))%P[H])]);
  function go(h,e,C){
    if(h>0 && 2n**BigInt(e)<2n**54n*P[h]){
      let r=Number((-C%P[h]+P[h])*inverse(e,h)%P[h]), t=BigInt(r);
      let v=(2n**BigInt(e)*t+C)/P[h];
      if(v>0n&&v<n0+2n**54n*t){
        for(let i=r;i<M;i+=Number(P[h])){removed+=weight[i];weight[i]=0;}
        return;
      }
    }
    if(h===H)return;
    for(let a=1;a<=maxE-(H-h-1)-e;a++){
      let C2=2n**BigInt(a)*C-P[h],e2=e+a,h2=h+1;
      let r=Number((-C2%P[h2]+P[h2])*inverse(e2,h2)%P[h2]);
      let any=false;for(let i=r;i<M;i+=Number(P[h2]))if(weight[i]){any=true;break;}
      if(any)go(h2,e2,C2);
    }
  }
  function pre(v,j,e){
    if(j===O){go(0,e,v);return;}
    if(v%3n===0n)return;
    for(let a=v%3n===1n?2:1;e+a+O-j-1<=cap;a+=2)pre((2n**BigInt(a)*v-1n)/3n,j+1,e+a);
  }
  pre(y,0,0);
}
```
All tested certificates have e<maxE+1 and h<=H; all exact least-positive representative tests pass. There is no reliance on an approximate slope or parity heuristic.

## Three archive splices
- [Two-place route coincidence](https://github.com/eliottcassidy2000/abstract-structures/commit/32b361371de58aced5ecfa3f903a78a98720c756): one affine ball in the common coordinate supplies selected ternary subcylinders. This is now used on the actual surviving dyadic frame, after not before transport.
- [Last-digit CRT packet guard](https://github.com/eliottcassidy2000/abstract-structures/commit/130e2df7fa77a6ba95dd41352f562448bf010b55): the intersection must keep the same final digit; here the weighted live array avoids counting classes already excluded by the independent bank.
- [Isolated live sign hidden by finite residues](https://github.com/eliottcassidy2000/abstract-structures/commit/8750580a1454a850d26fd4b3598e1e6e805c9adc): conditional collision can be concentrated at a particular comparison. Here 2 of 996 binary spill classes resist the tested joint extension entirely.

Next: adaptive renewal of the binary spill itself, not simply increasing H until near saturation; prove a same-mark descent continuation or a finite cutoff for the surviving product. No unconditional global Collatz result yet.
