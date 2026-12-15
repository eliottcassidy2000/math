# Cap-three residue decoding: uniform modulo eight, prime-wheel modulo seven through depth 63

**Follow-up.** The [all-depth dyadic two-spike proof](https://github.com/eliottcassidy2000/math/blob/ccbe95c1d5fb64f1e1141318cf90d31890dc089c/research/gilbreath_mod7_all_depth_two_spike_dyadic_rigidity.md) improves the finite prime-wheel result below: 7 is the least uniform modulus for consecutive prime labels above 3. The proof below still supplies the sharpness examples and the independent all-tape modulo-eight bound.

**Original theorem.** In a positive-depth absolute-difference cone on consecutive prime half-gaps, with all primes >5, the centered screen and the ordered raw half-gap residues modulo 8 determine the actual height whenever the **untrimmed screen** has maximum at most 3. The same works modulo any integer ≥8, without using primality. With the prime wheel at 3, 5 and 7, modulus 7 also suffices for depths through 63. The all-depth improvement is given in the follow-up linked above. Each modulus below 7 fails on actual consecutive primes. Thus an entire row of such screens is recovered cell by cell from one residue tape. A row only *known* to have height at most 3, or a screen forced below 4 by clipping, is not covered.

A centered screen is obtained from the raw range R and the gcd G of pairwise raw differences: G=0 gives {0}; otherwise it is the heights ≤R in one class 0 or G modulo 2G, with class fixed by the Pascal parity of normalized gaps. For a singleton screen there is nothing to decode. A nonsingleton with cap 3 has G=1, and R≤4. Indeed G≥2 would give two heights separated by at least 4; for G=1 the only nonsingletons are {0,2} (R≤3) and {1,3} (R≤4).

Put the ordered raw residues on a circle of length m. Since a lift has span ≤4, its cut is in a gap of length ≥m−4 between consecutive occupied residues. A chosen gap determines the raw shape up to common translation, which has no effect on positive-depth heights. For m≥9 there is at most one cut, and at m=8 two cuts would leave only two occupied residues separated by 4, giving G=4 rather than 1. For m=7 two cuts and at least three residues force the gaps to be 3,3,1; with only two residues a two-cut lift has G≥3. The two possible normalized words therefore use the matched alphabets (0,1,4) and (3,4,0), up to exchanging the two lifts. Both have range 4 and G=1, hence the common screen is necessarily {1,3} and both heights are odd.

**The small-prime veto through depth 63.** For q=3,5,7, each possible lift shifts all of its normalized letters by an unknown constant modulo q. Every prefix sum of its shifted half-gaps, starting at 0, must avoid the one residue corresponding to a prime divisible by q. At q=7 the common raw residue tape also forces the second shift to equal the first minus 3 modulo 7. At q=3,5 the two shifts can be independent; the forbidden prefixes are independent at all primes. Start with all choices of shifts and forbidden prefixes and discard a choice as soon as either prefix sum hits its forbidden value. Testing 91,506 surviving words of length up to 64 using all three letters finds none with two distinct odd heights. This is a **depth** bound with no prime-size cutoff: every consecutive-prime block above 5 must pass these three wheels.

**Sharpness on real prime blocks.** The modulus-six counterexample uses consecutive blocks (89,97,101,103) and (1823,1831,1847,1861). Half-gaps (4,2,1) and (4,8,7) have matching residues, common untrimmed {1,3} screens and actual heights 1 and 3. This also rules out moduli 1, 2 and 3. Modulo four use (743,751,757,761) and (983,991,997,1009): (4,3,2) and (4,3,6), common {0,2}, actual heights 0 and 2. Modulo five use (19559,19571,19577,19583,19597,19603) and (20089,20101,20107,20113,20117,20123): (6,3,3,7,3) and (6,3,3,2,3), common {1,3}, heights 3 and 1. For abstract gap tapes without prime constraints, modulus seven fails: (0,1,4,0,4,4) and (3,4,0,3,0,0) differ by the same residue 3 everywhere and can be translated to positive, slotwise matching residue tapes. Their heights are 3 and 1. Thus some primality constraint is needed at modulus 7.

Compare the [signature-specific wheel reduction](https://github.com/eliottcassidy2000/math/blob/ad891bf8e7c3bf0e3cadebd7c0e7f53a0699090c/research/gilbreath_prime_wheel_linearizes_screened_cubic_carry.md) and the [fixed-endpoint prime ambiguity](https://github.com/eliottcassidy2000/math/blob/a59d32d2741ef3c7d7a9a43e2ec634c76bb0379f/research/gilbreath_fixed_parity_cap_three_two_actual_prime_continuations.md). The claim is exact local recovery when the screen certifies the cap; it supplies no proof that the prime-2 wall admits such a screen.

### Finite wheel verification and actual-prime replay

```js
{
function configs(q,delta=null) {
 const z=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)
 if(delta===null||(b-a+q)%q===delta)for(let forbidA=1;forbidA<q;forbidA++)for(let forbidB=1;forbidB<q;forbidB++){
  const T=Array.from({length:q*q},(_,i)=>[0,1,2].map(j=>{
   const x=(i%q+a+[0,1,4][j])%q, y=(Math.floor(i/q)+b+[3,4,0][j])%q;
   return x===forbidA||y===forbidB?-1:x+q*y;
  }));z.push(T);
 }return z;
}


const banks=[configs(3),configs(5),configs(7,4)];
const start=banks.map(A=>A.map((_,i)=>i*(A[0].length)));
const M=banks.map(A=>A[0].length), t=[0], count=[], pat=[];
const H=a=>{while(a.length>1)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));return a[0];};
const N=64;
function rec(Q,n,mask){
 if(mask===7){count[n]=(count[n]??0)+1;
   let bitA=0,bitB=0;for(let j=0;j<n;j++)if((j&(n-1))===j){bitA^=pat[j]===1;bitB^=pat[j]===0;}if(bitA&&bitB){const u=H(pat.map(j=>[0,1,4][j])),v=H(pat.map(j=>[3,4,0][j]));
   if((u&1)&&(v&1)&&u!==v)t.push({p:pat.join(""),u,v});}}
 if(n===N||t.length>1)return;
 for(let a=0;a<3;a++){
 const S=Q.map((v,i)=>{const m=M[i], W=[];for(const o of v){const k=o%m,j=(o-k)/m,l=banks[i][j][k][a];if(l>=0)W.push(o-k+l);}return W;});
 if(S.some(x=>!x.length))continue;pat.push(a);rec(S,n+1,mask|1<<a);pat.pop();
 }
}
rec(start,0,0);if(t.length!==1||count.reduce((a,b)=>a+b,0)!==91506)throw Error(JSON.stringify(t));
console.log({words:91506,atLength64:count.at(-1)});
}

{
const N=20000000, sieve=new Uint8Array(N), p=[];
for(let j=2;j*j<N;j++)if(!sieve[j])for(let k=j*j;k<N;k+=j)sieve[k]=1;
for(let j=3;j<N;j+=2)if(!sieve[j])p.push(j);
const a=p.slice(1).map((v,i)=>(v-p[i])/2), gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const maps=Array.from({length:9},()=>new Map), best={}, count={};
for(let i=0;i<a.length;i++){
 let hi=a[i],lo=a[i],G=0;
 for(let t=1;t<=16&&i+t<a.length;t++){
  const v=a[i+t];hi=Math.max(hi,v);lo=Math.min(lo,v);if(hi-lo>4)break;
  G=gcd(G,v-a[i]);if(G!==1||t<2||hi-lo<2)continue;
  let bit=0;for(let j=0;j<=t;j++)if((j&t)===j)bit^=a[i+j]&1;
  if(bit+2>hi-lo||bit+4<=hi-lo)continue;
  count[t]=(count[t]??0)+1;
  let x=a.slice(i,i+t+1);while(x.length>1)x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));const height=x[0];
  for(let m=3;m<=8;m++){
   const key=t+":"+bit+":"+a.slice(i,i+t+1).map(v=>v%m).join("");
   const old=maps[m].get(key);
   if(old&&old.height!==height){const z={t,first:old.i,last:i,a:a.slice(old.i,old.i+t+1),b:a.slice(i,i+t+1),p:p.slice(old.i,old.i+t+2),q:p.slice(i,i+t+2),heights:[old.height,height],bit};if(!best[m]||t<best[m].t)best[m]=z;}
   else if(!old)maps[m].set(key,{i,height});
  }
 }
}
console.log({count,best});
}
```
