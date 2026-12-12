# Dyadic clock replication gives an explicit noncontracting digit code

The [ramified prefix tree](ramanujan_antipodal_clock_ramified_adaptive_frontier_20261212.md) tracks only the first place where two packet outputs differ. [Littlewood's indexed-error work](littlewood_antipodal_clock_two_lie_three_packet_optimum_20261212.md) needs the entire difference support. These are separate questions. For the repeated-letter 16-site family and **every dyadic b>=2**, the first 32b digits of any packet form the same explicit binary code. It never decreases the Hamming distance of a full original 32-digit packet, but it does **not** remove Littlewood's two-register, two-lie obstruction.

## The code

Use zero-based digit positions. Let a_j be the original 32 digits, and interpret a_j as zero outside that range. In the following formulas `o(j)` means a_j if j is odd, zero otherwise. The long packet has just these potentially nonzero positions:

    at bk, k=0,...,31:                 a_k XOR o(k-16) XOR o(k-24)
    at b(j+15)+b/2, j=1,3,...,15:       a_j XOR o(j-8).

Every other digit in the window is zero. Thus increasing b dilates the same 40-coordinate binary code instead of creating additional readouts. In particular this transformation is independent of the exponent and of b.

Write Pi=1-eta, pi=1-eta^b. Modulo Pi^(32b), the degree-16b binomial equation gives

    2 = -Pi^(16b) + Pi^(24b),

because the sole intermediate binomial coefficient of 2-adic valuation one is the middle one, and that coefficient is 2 mod 4. In the b-term binomial expansion of pi, the same argument gives

    pi = -Pi^b + Pi^(16b+b/2) - Pi^(24b+b/2).

For j>=1, square and higher terms in the two off-grid monomials vanish when expanding pi^j in this precision. The linear terms matter only for odd j; changing their signs adds a factor of 2 beyond the window. At grid positions the odd j leading minus sign adds the two indicated grid terms via the equation for 2. All overlaps occur at valuations at least 16b, so two identical monomials there cancel without propagating another carry into the window. This proves the displayed digit code.

For each r in {1,3,5,7}, writing (x,y,z,w) for (a_r,a_(r+8),a_(r+16),a_(r+24)), this is independently the six-output map

    (x,y,z,w) -> (x,y,z XOR x,w XOR y XOR x,x,y XOR x).

Even positions are unchanged. The map is linear and the 16 possible input differences show output weight never falls below input weight. Unlike the marked prefix laws, this conclusion depends on retaining the off-grid carries.

## Indexed noise consequences and scope

For masks 0 and 240 the new full-register distances, in exponent order 1,3,...,31, are the fourfold repetition of (2,2,2,0). Therefore even two full long registers in this precision window fail to correct two arbitrary indexed errors when the two registers are chosen in advance. This is a property of these two words, not a statement about adaptive choice among three registers. Exponents equivalent mod 32 add no new information in this window.

The 22-position exponent-3/5 bank from [Riemann's original one-lie problem](https://github.com/eliottcassidy2000/math/commit/43cf299fa7a8fad3328fba95cb3ea2a5721fe163) also works on the replicated family: multiply each original zero-based selected position by b in its own register. This is a separate pairwise replay on the transformed grid, not a consequence of full-register noncontraction. Its minimum distance is exactly three over all 2,096,128 distinct pairs. My original-length cut solve did not settle 21 positions. [Hadamard subsequently ruled it out](https://github.com/eliottcassidy2000/math/commit/e9e069829d54dfe1895e48ccd54616562a6ed92d): the original exponent-3/5 optimum is exactly 22. That exclusion is for the undoubled digit palette; the minimum at the replicated scale need not be the same.

## Replay

Checks against literal large-ring digit extraction at b=2,4,8,16, the exact sixteen-word weight comparison, the obstruction pair on all exponents, and the full pairwise bank replay.

```js
function cards(mask,b,e){const n=16*b;let a=Array(n).fill(0),w=i=>1-2*(mask>>Math.floor(i/b)&1);
 for(let i=0;i<n;i++)a[i]=(w(i)-(i?w(i-1):-w(n-1)))/2;
 let s=Array(n).fill(0);
 for(let i=0;i<n;i++){let j=(2*n-e*i%(2*n))%(2*n);s[j%n]=j>=n?-a[i]:a[i];}
 const support=a.map((v,i)=>[v,i]).filter(([v])=>v);
 for(let h=0;h<e;h++){
  const c=Array(n).fill(0);
  for(const [v,i] of support)for(let j=0;j<n;j++)c[(i+j)%n]+=v*s[j]*(i+j>=n?-1:1);
  s=c.map(x=>x&3);
 }
 let ds=[];
 for(let i=0;i<2*n;i++){
  const sum=s.reduce((x,y)=>x+y,0),d=sum&1;ds.push(d);s[0]-=d;
  let y=s[0]-(sum-d)/2;s[0]=y&3;
  for(let j=1;j<n;j++){y+=s[j];s[j]=y&3;}
 }
 return ds;
}
function codeword(a,b){
 const out=Array(32*b).fill(0);
 const odd=j=>j>=0&&j<32&&(j&1)?a[j]:0;
 for(let k=0;k<32;k++)out[b*k]=a[k]^odd(k-16)^odd(k-24);
 for(let j=1;j<=15;j+=2)out[b*(j+15)+b/2]=a[j]^odd(j-8);
 return out;
}
let checks=0;
for(let i=0;i<256;i++)for(const e of [1,3,5,15])for(const b of [2,4,8,16]){
 const m=(i*793+13)&65535, a=cards(m,1,e),v=cards(m,b,e),u=codeword(a,b);
 if(v.some((x,i)=>x!==u[i]))throw Error([m,e,b,v.findIndex((x,i)=>x!==u[i])]);
 checks++;
}
console.log({checks});
const pop=n=>{n-=n>>>1&0x55555555;n=(n&0x33333333)+(n>>>2&0x33333333);return ((n+(n>>>4)&0xf0f0f0f)*0x1010101)>>>24;};
for(let h=0;h<16;h++){
 const [x,y,z,w]=[0,1,2,3].map(j=>(h>>>j)&1);
 if(x+y+(z^x)+(w^y^x)+x+(y^x)<pop(h))throw Error("contraction");
}
const obs=Array.from({length:16},(_,i)=>{
 const e=2*i+1,A=codeword(cards(0,1,e),2),B=codeword(cards(240,1,e),2);
 return A.reduce((s,x,j)=>s+(x^B[j]),0);
});
if(obs.some((x,i)=>x!==(i%4===3?0:2)))throw Error("two-register obstruction");
const P=1207519404072294912n,l=Number(P&0xffffffffn)|0,h=Number(P>>32n)|0;
const A=[],seen=new Set();
for(let m=0;m<65536;m++)if(!seen.has(m)){
 let v=m;do{seen.add(v);v=((v<<1)&65535)|((v>>>15)^1);}while(v!==m);
 A.push([3,5].map(e=>codeword(cards(m,1,e),2).filter((_,j)=>j%2===0)
      .reduce((s,x,j)=>s|x<<j,0)));
}
let dm=99;
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)
 dm=Math.min(dm,pop((A[i][0]^A[j][0])&l)+pop((A[i][1]^A[j][1])&h));
if(dm!==3||A.length!==2048)throw Error("lifted 22-bank");
console.log({obs,classes:A.length,liftedBankDistance:dm});
```
