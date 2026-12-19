# The uniform return clocks have distinct ternary divisibility

Use the [tribonacci return recurrence](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md), s≥2. Strip the two independent seven rotations by putting f_s=H(T_s)/49. The interval–interval sequence never has 27 dividing f_s. For the interval–Paley and Paley–Paley sequences normalize further by 9 and 81 respectively and call the results g_s. In either of the latter sequences, for every k≥3 there is exactly one residue class modulo 13·3^(k−2) with 3^k | g_s. At k=3 the classes start at 30 and 13 modulo 39.

## Proof and finite certificate

Take state v_s=(g_s,g_(s+1),g_(s+2),g_(s+3)), using g=f in the interval–interval case, and T(x,y,z,w)=(y,z,w,2w−x). The normalized start rows below come directly from the first four tribonacci counts; in particular the forced factors persist by the recurrence. Put S=T^39. We have T^13≡I mod 3 and S≡I mod 9. For every mod-three root in a window of 39, the first coordinate of (S−I)v_s vanishes mod 27 (check below). It continues to vanish on that 39-step phase because the next difference is divisible by 81, from (S−I)². Thus the replay gives precisely all mod-27 roots, including none in the interval–interval clock.

On each surviving phase the stride-39 difference instead has *exact* valuation three, with unit residues 1 and 2 after dividing by 27, as in the certificate. At stride (39·3^r) the scalar has a difference of exact valuation (r+3): the linear binomial term is (3^r(S-I)v_s); each term of order i≥2 has valuation at least (r-v_3(i)+2i≥r+4). The normalized unit digit remains unchanged over all 39-step phases from that original root, since (S−I)² is divisible by 81. The three candidate subphases therefore give three distinct next ternary digits. Exactly one lifts, proving the stated progression at every precision.

```js
const T=[[0,1,0,0],[0,0,1,0],[0,0,0,1],[80,0,0,2]];
const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,i)=>s+x*b[i][j],0)%81));
let S=T.map((r,i)=>r.map((_,j)=>+(i===j)));
for(let j=1;j<=39;j++){S=mul(S,T);if(j===13&&S.some((r,a)=>r.some((x,b)=>(x-+(a===b))%3)))throw Error("T13");}
if(S.some((r,a)=>r.some((x,b)=>(x-+(a===b))%9)))throw Error("T39");
const starts=[[81281,95481,190337,367099],[9163,10815,21555,41533],[1033,1225,2441,4699]];
const step=v=>[v[1],v[2],v[3],(2*v[3]-v[0]+81)%81];
const dot=(r,v)=>r.reduce((s,x,i)=>s+x*v[i],0)%81;
const out=[];
for(const u of starts){
 let v=u.map(x=>x%81),roots=[];
 for(let s=2;s<=40;s++){
  if(v[0]%3===0&&(dot(S[0],v)-v[0])%27)throw Error("period");
  if(v[0]%27===0)roots.push([s,((dot(S[0],v)-v[0]+81)%81)/27]);
  v=step(v);
 }
 out.push(roots);
}
if(JSON.stringify(out)!=="[[],[[30,1]],[[13,2]]]")throw Error(JSON.stringify(out));
```
The natural density of high ternary divisibility in either normalized clock is therefore (1/(13·3^{k-2})) for k≥3. This is an exact divisibility result, not a prime-coverage theorem.
