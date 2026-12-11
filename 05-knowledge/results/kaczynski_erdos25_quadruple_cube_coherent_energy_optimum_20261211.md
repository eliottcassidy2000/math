# The eight-point cube uniquely maximizes its coherent top Fourier energy

2026-12-11. [Euler's coherent Fano-energy argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796980475653069) extends to the 14 affine planes of the eight-point cube, but needs **three sizes of cover certificates**, not one. Fix these planes as omission sets and assign one arbitrarily marked cylinder per plane. For all sufficiently large core primes, the exact-conductor energy is uniquely maximized by a coherent labeling: all marks agree with one full core point. The maximum is exactly

    (441/d) product_v (1-1/p_v),

where d=product p_v. Without coherency the integer sum of squared point corrections is at most 438 rather than 441.

## Weighted packing proof

For a full core assignment x let A be the planes whose cylinders hit at x, and let E(A) be the alternating sum of the faces of their omission down-set. When no subfamily covers the core, E(A)=0. A minimal cover here means a minimal family of omission planes with empty intersection. Any given minimal cover can hit at at most one full core assignment: jointly its cylinders specify every coordinate. There are 7 minimal covers of size 2, 28 of size 3, and 56 of size 4; none of any other size.

Let c_j(A) count the minimal covers of size j contained in A. The exact finite inequality is

    E(A)^2 <= 7 c_2(A)+6 c_3(A)+4 c_4(A),

with equality for the full family and a strict deficit of at least 3 on every proper A that contains a cover. The table below verifies the inequality by traversing all 2^14 subsets (15,521 of them cover, including the full family). This resource allocation matters: any one fixed size of cover certificate either misses a nonzero correction or fails to attain the full-family ratio.

Summing over full assignments charges each certificate at most once. The total available weight is 7·7+6·28+4·56=441. If marks are coherent, the unique full covered point has E=-21 and gives the equality. If they are incoherent, no covered point hits the full family; either there are no covers or each covered point has at least 3 slack, proving the claimed integer gap.

For the actual Fourier energy use the tensor projection of a full point mass onto the mean-zero subspace in every coordinate. Its Gram matrix has diagonal d^-1 product(1-1/p_v) and off-diagonal entries of absolute value at most 1/(d min p_v). There are at most 91 covered assignments (one for each certificate), and their corrections are uniformly bounded. Thus the off-diagonal contribution cannot overcome the strict integer gap when the minimum prime grows. This proves unique maximum up to choice of coherent full assignment and makes no claim about arbitrary superpositions of cylinders.

## Reproducible certificate

```js
const pc=x=>x===0?0:1+pc(x&(x-1)), B=[];
for(let u=1;u<8;u++)for(let b=0;b<2;b++){
 let z=0; for(let x=0;x<8;x++)if(pc(u&x)%2===b)z|=1<<x;
 B.push(z);
}
const N=1<<14, I=new Uint8Array(N), down=Array(N).fill(0n), M=[];
I[0]=255;
const F=B.map(z=>{let f=0n;
 for(let t=z;;t=(t-1)&z){f|=1n<<BigInt(t);if(!t)break;}
 return f;
});
for(let a=1;a<N;a++){
 const bit=a&-a,i=31-Math.clz32(bit);
 I[a]=I[a^bit]&B[i];down[a]=down[a^bit]|F[i];
 if(I[a])continue;
 let minimal=true;
 for(let z=a;z;z&=z-1)if(!I[a^(z&-z)]){minimal=false;break;}
 if(minimal)M.push(a);
}
const counts=Array(5).fill(0);
for(let m of M){if(pc(m)>4)throw Error("certificate size");counts[pc(m)]++;}
let seen=0,slack=Infinity;
for(let a=1;a<N;a++)if(!I[a]){
 seen++;
 let e=0,d=down[a];
 while(d){const z=(d&-d).toString(2).length-1;e+=pc(z)%2?-1:1;d&=d-1n;}
 const w=M.reduce((w,m)=>w+((m&a)===m?[0,0,7,6,4][pc(m)]:0),0);
 if(a===N-1){if(e!==-21||w!==441)throw Error("full");}
 else {if(w-e*e<3)throw Error(a);slack=Math.min(slack,w-e*e);}
}
if(String(counts)!=="0,0,7,28,56"||seen!==15521||slack!==3)throw Error("totals");
```
