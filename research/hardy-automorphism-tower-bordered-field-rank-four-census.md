# Which six-plus-one borders actually support seven probes?

[Littlewood's bordered field](https://github.com/eliottcassidy2000/math/blob/398a2fc0cf76de228d5fa047d04d3b7c00e569e6/research/littlewood-tower-seven-uniform-probes-bank-rank-four.md) attains seven probes for one rank-four bank. [Erdős](https://github.com/eliottcassidy2000/math/blob/01807801df1dd61a85c817c2a2cc892ad20f6e8a/research/erdos-automorphism-tower-bordered-field-probe-ceiling.md) rules out all rank-five banks in the family. The rank-four subspaces are not interchangeable: the complete census below includes trace-one coefficients for which **not one rank-four subspace works**.

Use K=F₂[t]/(t⁶+t+1) with polynomial-bit labels. Let k have absolute trace 1, and let A_k(v)(a,b)=(va+v³²b,Tr(kv³²a)). Of the 651 rank-four subspaces of K, the number supporting 0, 2, or 4 rank-one seam matrices is exactly:
```
 k up to squaring   0 seams   2 seams   4 seams
 32,33                 399       189        63
 34                    462       126        63
 40,41                 399       126       126
 58                    651         0         0
```
Each label listed has its own row counts; squaring simultaneously transports A, the subspace and the seam, so these six representatives cover all 32 trace-one coefficients. Every seam that works for any rank-four bank individually works at precisely 47 of the 63 nonzero field addresses. Even among those 47-address seams the arrangements differ: at k=32 exactly 126 such seams contain two banks and 126 contain three; at k=40 exactly 126 contain two and 126 contain four. These are exact counts for one bordered family, not general impossibility for seven probes at ranks five or six.

## Exact replay

The inverse at a nonzero address is short. For output (u,b), put x=v³¹. Then the last coordinate of its inverse image is B=b+Tr(kux), and the first is x²u+xB. By the rank-one determinant formula, a seam wq is compatible at v iff q(A_k(v)⁻¹w)=0. Nonzero output labels w and nonzero binary coordinate rows q name each rank-one seam exactly once over F₂. Generate subspaces by adjoining one outside vector and deduplicate by their 64-bit masks.
```js
const mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&64)a^=67;}return s;};
const pow=(a,k)=>{let s=1;while(k){if(k&1)s=mul(s,a);a=mul(a,a);k>>=1;}return s;};
const tr=a=>{let s=a;for(let i=1;i<6;i++){a=mul(a,a);s^=a;}return s;};
const par=a=>{let b=0;while(a){a&=a-1;b^=1;}return b;};
const bit=Array.from({length:64},(_,i)=>1n<<BigInt(i));
let sp=new Map([[1n,[0]]]);
for(let d=0;d<4;d++){
 let next=new Map;
 for(const [mask,L] of sp)for(let a=1;a<64;a++)if(!(mask&bit[a])){
  let coset=L.map(x=>x^a), key=coset.reduce((s,x)=>s|bit[x],mask);
  if(!next.has(key))next.set(key,L.concat(coset));
 }
 sp=next;
}
const banks=[...sp.keys()], reps=[];
for(let k=1;k<64;k++)if(tr(k)){
 let y=k,seen=false;for(let l=0;l<6;l++,y=mul(y,y))seen||=reps.includes(y);
 if(!seen)reps.push(k);
}
for(let k of reps){
 let counts=banks.map(()=>0), tails={};
 for(let w=1;w<128;w++){
  const inv=Array.from({length:64},(_,v)=>{
   if(!v)return 0;
   const x=pow(v,31),u=w&63,B=(w>>6)^tr(mul(k,mul(x,u)));
   return (mul(mul(x,x),u)^mul(x,B))|(B<<6);
  });
  for(let q=1;q<128;q++){
   let good=1n,n=0,h=0;
   for(let v=1;v<64;v++)if(!par(q&inv[v])){good|=bit[v];n++;}
   for(let i=0;i<banks.length;i++)if((good&banks[i])===banks[i]){counts[i]++;h++;}
   if(h){const key=n+":"+h;tails[key]=(tails[key]||0)+1;}
  }
 }
 const hist={};for(let n of counts)hist[n]=(hist[n]||0)+1;
 console.log(k,hist,tails);
}
```
