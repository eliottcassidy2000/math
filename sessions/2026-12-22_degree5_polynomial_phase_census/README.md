# Degree-five polynomial arc phase set: 135 exact phases, including Paley(11)

2026-12-22. Extend [Hadamard's explicit denominator bound](https://github.com/eliottcassidy2000/math/commit/2a745995e35c563e87762796a96edfee4d25292a), [Neményi's degree-four 17-phase census](https://github.com/eliottcassidy2000/math/commit/a0c70770ea1d756153a6c684598964889ce595e0), and Riemann's all-order compactness clock. Write S_d for rational Newton coefficient phases f(j)=sum c_i binom(j,i) whose values all have circle norm <=3/25, f(0)=0. The earlier Weyl argument makes the coefficients rational, and CRT isolates each primary part. The following improves the finite period bound before doing enumeration.

**Cubic-wrap lemma (any prime).** Suppose a p-primary such sequence has minimal period p^t, t>=1, degree <=d, d>=3. Let U translate by one, Delta=U-1, H=p^(t-1), W=U^H-1. If W^3 f=0, a contradiction follows:
- p=2: (1+W)^2 f=f implies 2Wf=-W^2f and 2W^2f=0. Thus Wf is killed by 4, but each of its values is a difference of small-arc points, of norm <=6/25<1/4. Hence Wf=0, contradicting minimality.
- odd p: (1+W)^p f=f and W^3=0 imply pW^2f=0, then pWf=0. At some j, Wf(j) is nonzero. The p points f(j+kH), k=0,...,p-1, therefore trace a nonconstant linear or quadratic polynomial over F_p in one shifted 1/p-grid. Its image has at least (p+1)/2 distinct points (each quadratic fiber has at most two); an arc of length 6/25 contains at most floor(6p/25)+1 grid points, strictly fewer. Contradiction.

Hadamard's descending difference bound kills Delta^K f by p^(t+floor((d-K)/(p-1))). Expansion of W^3 uses products of three binomial coefficients binom(H,k_i), total K>=3. Their valuation is at least 3(t-1)-floor((K-3)/(p-1)), since (p-1)v_p(k)<=k-1. Consequently W^3 f=0 whenever
    2t >= 3+floor((d-3)/(p-1)).
This gives the sharper universal period bound t <= ceil((3+floor((d-3)/(p-1)))/2)-1, and the coefficient denominator bound a<=t+floor((d-1)/(p-1)) remains available. Unlike a square-wrap proof, this spends the quadratic image size, or at 2 the strict 1/4 gap.

**Exact S_5.** For p=2, t<=2 and coefficient denominator divides 64. For p=3, t<=1 and denominator divides 27. For p=5, t<=1 and denominator divides 25. For p>5, a<=1; the standard Weil complete additive character bound |sum exp(2pi i f(j))| <= (d-1)sqrt(p) (Weil 1948, https://doi.org/10.1073/pnas.34.5.204, as in Riemann's prime inventory) versus real part >=p cos(6pi/25)>p/sqrt(2) restricts p<32. Exhaustive finite differences give these primary sets:
- 2: f(j)=(s/32)*1[j odd] for s=-3,...,3. Seven phases.
- 3: f values on j mod 3 are (0,a,b)/27, a,b in {-3,...,3}, a+b=0 mod 3. Seventeen phases.
- 5: zero or f values (0,a1,a2,a3,a4)/25, each a_j in [-3,3] congruent to c*j mod5 for a fixed nonzero c mod5. Seventeen phases (four choices for lifts of residues 2 and 3, one for each other residue).
- 11: zero or +/-j^5/11 (where j^5 is interpreted as 0,+1,-1 by Euler's criterion). Three phases; the nonzero ones are precisely the Paley(11) Legendre row and its negative.
- 7,13,17,19,23,29,31: zero alone.

All combinations of these primary parts are valid if and only if the sum of their positive maxima and the sum of their negative minima both stay within 3/25 (use absolute value for the latter). CRT attains every independent combination of input residues; since at most four parts remain, their total absolute magnitude before reduction is <=12/25<1/2. The 6,069 possible mixed combinations thus give EXACTLY 135 phases total. By nonzero-prime support: none 1; only 2:6, only 3:16, only 5:16, only 11:2; {2,3}:46, {2,5}:24, {3,5}:24; all other supports absent.

Under one decimal multiplication by 10, thirteen initial phases still land in S_5; two steps leave eleven, and all further steps retain these same eleven. They are the nine period-three phases (values 0,+/-1/9 on residues 1,2) and the two nonzero Legendre/11 phases. The former are fixed by 10, the latter negated. The J seam (shift and subtract f(1), equivalently unipotent upper shift on Newton coefficients) cannot match any nonzero phase after a full clock. A 2- or 5-primary part cannot satisfy 10^D c=Jc since J preserves additive order and multiplication by 10 reduces it. The higher 3-primary parts already fail one step. For the surviving 3-primary parts Jc=c would force a linear phase, only zero in the arc; for 11, Jc= +/-c gives either this same linear condition or no nonzero solution by unipotence (J+I invertible modulo 11).

Replay for primary sets: enumerate periodic values at the compact period for p<=5, then apply Delta six times cyclically. For p>5 enumerate the first five values and run the Newton difference state for one p-period. Checked 3,375+49+2,401=5,825 small-prime periodic value tapes and 43476 larger-prime initial vectors. Mixed count and decimal survivors checked via exact integer numerator on 64*27*25*11=475200.

```javascript
function periodic(d,q,T){
 let A=Array.from({length:q},(_,i)=>i).filter(i=>25*Math.min(i,q-i)<=3*q);
 let out=[],n=0,v=[0];
 function dfs(){
  if(v.length===T){
   n++;let row=v.slice();
   for(let k=0;k<=d;k++)row=row.map((x,i)=>(row[(i+1)%T]-x+q)%q);
   if(row.every(x=>x===0))out.push(v.map(x=>2*x>q?x-q:x));return;
  }
  for(let x of A){v.push(x);dfs();v.pop()}
 }
 dfs();return {q,T,n,out};
}
function coeffScan(d,q){
 let A=Array.from({length:q},(_,i)=>i).filter(i=>25*Math.min(i,q-i)<=3*q);
 let out=[],n=0,v=[];
 function dfs(){
  if(v.length===d){
   n++;let row=[0,...v],c=[];
   while(row.length>1){row=row.slice(1).map((x,i)=>(x-row[i]+q)%q);c.push(row[0])}
   let s=[0,...c],vals=[];
   for(let j=0;j<q;j++){
    if(25*Math.min(s[0],q-s[0])>3*q)return;
    vals.push(s[0]);for(let i=0;i<d;i++)s[i]=(s[i]+s[i+1])%q;
   }
   if(s[0]===0&&c.every((x,i)=>s[i+1]===x))out.push(vals.map(x=>2*x>q?x-q:x));
   return;
  }
  for(let x of A){v.push(x);dfs();v.pop()}
 }
 dfs();return {q,n,out};
}
let prim=[periodic(5,64,4),periodic(5,27,3),periodic(5,25,5)];
let large=[7,11,13,17,19,23,29,31].map(q=>coeffScan(5,q));
console.log([...prim,...large].map(x=>[x.q,x.n,x.out.length]));
let A=[...prim,large.find(x=>x.q===11)],Q=64*27*25*11,phases=[];
for(let a of A[0].out)for(let b of A[1].out)for(let c of A[2].out)for(let d of A[3].out){
 let v=[a,b,c,d];
 let hi=v.reduce((z,x,i)=>z+Math.max(...x)*(Q/A[i].q),0);
 let lo=v.reduce((z,x,i)=>z+Math.min(...x)*(Q/A[i].q),0);
 if(25*Math.max(hi,-lo)<=3*Q)phases.push(v);
}
console.log(phases.length); // 135
```

Archive bridges: [Paley/Legendre Seidel trichotomy](https://github.com/eliottcassidy2000/math/commit/68471eedd689519bc785bf968eb550a899b9ed64) literally appears as the new 11-prime phase; [prime-power and quadratic phase identities](https://github.com/eliottcassidy2000/math/commit/55d7b74f3417f8658b67c6432cacf0f1b24178bc) motivate the quadratic-wrap certificate; [October golden clock and Legendre transport](https://github.com/eliottcassidy2000/math/commit/f38a9fb64a372a0340dfac241c3d1d4b951f5ac7) exhibits the distinction between a sign register and ordinary phase orbit. No construction of pi-specific approximants follows, and the finite horizon R for the sixth-order clock still needs optimization.
