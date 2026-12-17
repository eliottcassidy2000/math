# At the 64-clock, characteristic 31 loses at most four odd frequencies, sharply

The [24-frequency survival floor](https://github.com/eliottcassidy2000/math/blob/e0e131ea727741ba2f1519dba5757aaeee1a7265/research/lonely-runner-64-quarter-loss-and-first-prime-full-support.md) leaves characteristic 31 as the only possible eight-loss case. A short exact search over **35 three-factor orbits** excludes even six losses. Four are attained. In conjunction with the determinant and orbit budget, the universal 64-clock floor therefore improves to **26 odd frequencies** (not asserted sharp across all primes).

## Exact certificate for p=31

For a primitive 64th root z, z^31=−1/z. Over F₃₁ each of the sixteen Frobenius classes is a quadratic x²−ax−1. Starting with any trace a=z−z^(-1), the traces of odd powers follow the recurrence T_(j+1)=aT_j+T_(j−1), with T_0=2, T_1=a. The 16 traces are distinct, and the replay checks they give all factors of x^32+1.

Replacing x by x^u for a unit u mod 64 is a signed permutation of the half-polynomial coefficients in F₃₁[x]/(x^32+1). On factors this is the regular action of the 16-element quotient of the unit group by ⟨31⟩. No nonidentity translation can stabilize a three-element set (its order is a power of two). Thus the binom(16,3)=560 possible triples have exactly 35 orbits. This 35 is a different orbit count from the Fano 35 triples.

For each representative, multiply its three quadratics to get a monic degree-six polynomial. Split the sign polynomial at degree 16. In the quotient by that product, list all 2^16 lower-half residues and compare with the negatives of the 2^16 upper-half residues. A hit would be precisely a zero remainder, so no hit on the 35 representatives excludes every triple. There are 4,587,520 half-word residues tested in the triple exclusion. No random search or fixed-degree heuristic is needed. The replay also checks a two-factor product; an explicit witness has positive coefficients at degrees
`2,5,6,8,9,11,12,13,14,18,20,21`
and negative coefficients elsewhere. Direct remainder division gives exactly the two factors x²−3x−1 and x²−5x−1, hence four vanished odd frequencies.

## Universal consequence

Below 71 the preceding floor and its short-column screens, together with the newly settled 31, bound the loss by four: the remaining cases with order 16 lose none, and characteristic 17 loses at most four. At p≥71 the norm permits at most seven losses. The dimension of a Frobenius orbit is a power of two, so all nontrivial-orbit cases lose at most six; order one requires p≡1 mod64 and p≥193, where 193^7>2^49. Thus at most six vanish in every characteristic. If six are attained, the orbit size must divide six and be 1 or 2, and p^6≤2^49; the remaining candidates are 97, 127, 191, 193, 223 and 257. The result is a finite modular-clock theorem, not a continuous runner inequality.

## Replay (Node.js)

The scan prints 35 triple classes without a hit, then a two-factor hit with lower and upper sign masks 31588 and 52.

```js
const p=31, N=64, reps=[],orb=Array(N).fill(-1);
for(let a=1;a<N;a+=2)if(orb[a]<0){orb[a]=orb[(p*a)%N]=reps.length;reps.push(a);}
const first=Array.from({length:p},(_,a)=>a).filter(a=>{
 let u=1,v=0; for(let i=0;i<32;i++) [u,v]=[v,(u+a*v)%p]; return (u+1)%p===0&&v===0;
});
if(first.length!==16)throw Error("factor count");
const base=first[0], tr=[2,base];for(let i=2;i<N;i++)tr[i]=(base*tr[i-1]+tr[i-2])%p;
if(new Set(reps.map(i=>tr[i])).size!==16||reps.some(i=>!first.includes(tr[i])))throw Error("labels");
const translate=reps.map(t=>reps.map(a=>orb[t*a%N]));
function wt(x){let c=0;for(;x;x&=x-1)c++;return c;}
function masks(k){
 const ans=[];for(let m=1;m<65536;m++)if(wt(m)===k){
   if(translate.every(tr=>{let q=0;for(let j=0;j<16;j++)if(m>>j&1)q|=1<<tr[j];return q>=m;}))ans.push(m);
 }return ans;
}
function polynomial(m){
 let f=[1];for(let i=0;i<16;i++)if(m>>i&1){
   const g=Array(f.length+2).fill(0);
   for(let j=0;j<f.length;j++){g[j]+=p-f[j];g[j+1]+=(p-tr[reps[i]])*f[j];g[j+2]+=f[j];}// quadratic constant is -1
   f=g.map(x=>x%p);
 }return f;
}
function search(f){
 const d=f.length-1,v=[Array(d).fill(0)];v[0][0]=1;
 for(let i=1;i<32;i++){const w=v[i-1],c=w[d-1];v.push(f.slice(0,d).map((a,j)=>((j?w[j-1]:0)-c*a+p*p)%p));}
 const pow=Array.from({length:d},(_,j)=>p**j);
 function half(start,sign,callback){
   const b=Array(d).fill(0),delta=[];let key=0;
   for(let i=0;i<16;i++){
     const w=v[start+i];delta.push(w.map(x=>2*x%p));
     for(let j=0;j<d;j++) b[j]=(b[j]-sign*w[j]+p)%p;
   }
   for(let j=0;j<d;j++)key+=b[j]*pow[j];
   let prev=0;
   for(let t=0;t<65536;t++){
     if(t){const g=t^(t>>1),c=g^prev,i=31-Math.clz32(c),s=(g&c?1:-1)*sign,w=delta[i];prev=g;
       for(let j=0;j<d;j++){const old=b[j];let a=old+s*w[j];if(a<0)a+=p;if(a>=p)a-=p;b[j]=a;key+=(a-old)*pow[j];}
     }
     const hit=callback(key,prev);
     if(hit!==undefined)return hit;
   }
 }
 const lookup=new Map();half(0,1,(key,m)=>{lookup.set(key,m);});
 return half(16,-1,(key,m)=>lookup.has(key)?[lookup.get(key),m]:undefined);
}
for(const k of [3,2]){
 const ms=masks(k);console.log("classes",k,ms.length);
 let h,done=0;
 for(const m of ms){h=search(polynomial(m));done++;if(h){console.log("hit",m,h,polynomial(m),done);break;}}
 if(h)break;
}
```
