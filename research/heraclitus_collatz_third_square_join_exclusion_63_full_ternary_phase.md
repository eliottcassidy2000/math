# The fixed Collatz pair has no third fresh square join through 63 reverse steps

For the fixed two winning length-32 tapes, the original pair is sharp: no pair with both lengths at most 31; a genuine (32,32) pair exists. This note strengthens only the separate **third**-join search: for all k≥7, no smaller positive source joins the initial repeated `110` ascent by a fresh tape of length at most **63** with square raw sum. Later landings and other initial tape pairs are not covered. This is not a Collatz proof.

## What changed

[Parmenides's pinned length-61 proof and executable census](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) keeps the shared norm −5 clock and feeds five ternary digits into the final prime tests. Use the same height cutoff, affine backward-tape enumeration and filters with L=63. The height/shared-ternary census has 6,112,806 endpoints and 273,145 survive the dyadic square test. The five-digit phase filters leave exactly the following three. They are not actual square joins.

| Forward landing | Reverse length | Odd inverses | Full ternary digits | Veto prime |
|---:|---:|---:|---:|---:|
| 4 | 63 | 41 | 18 | 8191 |
| 4 | 62 | 40 | 17 | 1459 |
| 4 | 63 | 42 | 19 | 3889 |

The new step gets **all** ternary digits fixed by each tape, without constructing an orbit of exponential size.

## Ternary inverse to the Pell clock

Let w²=6, U=5+2w and u_e+v_e w=(1+w)U^e. In Z₃[w], write W=U^6=a+bw. Here v₃(b)=2 and a≡1 mod 3. For W^(3^j)=a_j+b_j w, the norm identity and cubing give
```
v3(b_j)=2+j,    v3(a_j−1)=1+2v3(b_j),
b_(j+1)=3 b_j (a_j²+2 b_j²).
```
Any power of W whose exponent has order j has the same leading b-order as W^(3^j), by binomial expansion (or inversion for a negative power). Since u_e is a 3-adic unit, for e=r+6t and e'=r+6t' the difference v_e−v_e' has order 2+v₃(t−t'). The six values v_r mod 9 are (1,7,6,8,2,3); their valuations are 1 only for r=2,5, and 0 otherwise. The sum v_e+v_e' has the same order as v_r. Consequently within each of the six exponent classes
```
v3(v_e²−v_e'²) = 2+v3(v_r)+v3(t−t').
```
The first 2+v₃(v_r) digits of v² are fixed. After that, the three next digits of t give exactly three distinct next digits of v², so recover t one digit at a time. This counts or reconstructs all phases using O(h) ring operations at h ternary digits. For h≥2, any admissible square residue gives exactly two classes: paired r=0,3; r=1,4; or r=2,5. Their initial square residues are respectively 1 mod 9, 4 mod 9 and 9 mod 27 (for just two digits the last is 0 mod 9). It is essential here that the first cubing of U² gains two ternary digits; assuming uniform one-digit gain starting at U² gives the wrong residues.

The tape fixes v² mod 3^(h−20−g), with g=2 floor(j/3)+(j mod 3). Indeed with P=14755320499, J=3^20, K=92064214136, R=2944409909, B=R+Jt, and (8Jv²+K)=PB, solve ca B+2^j co=0 modulo 3^h. Here ca has exactly g factors of 3 (since 2^ell+3^h is a 3-adic unit). Division by 3^(20+g) determines t uniquely modulo 3^(h−20−g), and then v². Merge the resulting phase classes with the already pinned P−1 and 2^17 exponent classes. For each displayed prime p, U has period dividing p−1 if 6 is square in F_p, and p+1 otherwise (norm one in F_(p²)). The square check over each prime only needs CRT agreements at the corresponding gcds, not a global period scan.

## Replay

Run the linked census with `const L=63` and replace its final count assertion by `assert(result.counts.join() === '6112806,273145')` and its assertion on `open.length` by a print of `open`. The returned three tapes are the seeds of this independent final check. This check reconstructs the full ternary phases and tests the three claimed vetoes directly. The digit inverse was additionally compared with full finite orbits for every square-residue address through depth 8, and checked on witnessed phases up through depth 80 (9,912 tests total).
```js
const mod=(v,n)=>(v%n+n)%n;
const mul=([u,v],[x,y],p)=>[mod(u*x+6n*v*y,p),mod(u*y+v*x,p)];
const pow=(b,e,p)=>{let z=[1n,0n];for(;e;e>>=1n,b=mul(b,b,p))if(e&1n)z=mul(z,b,p);return z;};
const U=[5n,2n],S=[1n,1n];
function ballot(x,h){
 const M=3n**BigInt(h),W=pow(U,6n,M);let rows=[];
 for(let r=0;r<6;r++){
  let z=mul(S,pow(U,BigInt(r),M),M),base=r%3===2?3:2,q=3n**BigInt(Math.min(base,h));
  if(mod(z[1]*z[1]-x,q))continue;
  let n=BigInt(r),d=6n,J=W;
  for(let i=base;i<h;i++){
   q*=3n;
   const z1=mul(z,J,M),cand=[z,z1,mul(z1,J,M)];
   const a=cand.findIndex(v=>!mod(v[1]*v[1]-x,q));
   if(a<0)throw Error("nonunique lift");
   z=cand[a];n+=BigInt(a)*d;d*=3n;J=pow(J,3n,M);
  }
  rows.push([n,d]);
 }
 return rows;
}
const P=14755320499n,J=3n**20n,K=92064214136n,R=2944409909n;
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
const ES=[23573n,64920n,89109n,130456n];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=(a,m)=>{let b=m,u=1n,v=0n;for(a=mod(a,m);b;){const q=a/b;[a,b]=[b,a%b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error('inv');return mod(u,m);};
function classes(t){
 const [j,l,h,c,w,k,caa,coo]=t, ca=BigInt(caa),co=BigInt(coo), H=3n**BigInt(h),D=2n**BigInt(j),g=BigInt(2*Math.floor(j/3)+j%3),Q=3n**(BigInt(h)-g-20n);
 const dt=J*3n**g;if((ca*R+D*co)%dt)throw Error('census');
 const z=mod(-(ca*R+D*co)/dt*inv(ca/3n**g,Q),Q);
 const x=mod(((P*R-K)/J+P*z)*inv(8n,Q),Q);
 return [D*H*P,8n*J*ca,ca*K+D*co*P,ballot(x,Number(BigInt(h)-g-20n)),x.toString(),Q.toString()];
}

const cases=[[4,63,41,"-748240331314001081904","001110001111111000011011011011011010111111110111010111111110000",7,"1233801947178690179697","-1003551305954196586725"],[4,62,40,"-100070154515562772149","00111010111111100010110100100001011111110101111111100111101011",7,"452772489892076551035","-185173812728961273756"],[4,63,42,"-491166825213865029597","001110101111111000101101101101100010011111111011111101101101011",7,"3203343751545912645459","-1257099749134451544060"]];
for(const [i,p] of [8191,1459,3889].entries()){
  for(let q=2;q*q<=p;q++)if(p%q===0)throw Error('not prime');
  const [F,A,B,phase]=classes(cases[i]), pp=BigInt(p);
  const isSq=new Set(Array.from({length:p},(_,v)=>BigInt(v*v%p)));
  const d=BigInt(isSq.has(6n)?p-1:p+1);
  const dot=(a,b,m)=>mod(a-b,m)===0n;
  function same(a,m,b,n){return dot(a,b,gcd(m,n));}
  let z=S;
  for(let e=0n;e<d;e++,z=mul(z,U,pp)){
    if(!isSq.has(mod((A*z[1]*z[1]+B)*F,pp)))continue;
    const crt=phase.some(([s,m])=>E.some(r=>ES.some(t=>
      same(e,d,s,m)&&same(e,d,r,P-1n)&&same(e,d,t,131072n)&&
      same(s,m,r,P-1n)&&same(s,m,t,131072n)&&same(r,P-1n,t,131072n))));
    if(crt)throw Error('not vetoed');
  }
  if(z.join()!==S.join())throw Error('period');
  console.log(cases[i].slice(0,3),p,phase.map(x=>x.map(String)));
}
```
