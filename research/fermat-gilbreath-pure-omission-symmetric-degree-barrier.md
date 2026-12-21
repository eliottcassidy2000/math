# Full symmetry obstructs the lowest-degree pure omission response

**Exact abstract result.** Let h be an integer height table on the Boolean cube with 2d named omission switches. Assume every proper mask has height 0 or 1, and the full mask has height at least 2. As [Hardy observed](https://github.com/eliottcassidy2000/math/blob/b23dca288128ea8acbc22f117eaae3be3fa98ab7/research/hardy-gilbreath-three-omissions-delayed-and-zero-cubic.md), the multilinear degree is at least d because h(h−1) is a nonzero multiple of the full AND. This bound can always be reached abstractly: split the labels into two equal blocks and add their two ANDs. But **no fully permutation-invariant table reaches degree d for d≥3**. The only symmetric extremal cases are d=1 (height 2) and d=2 (height 3). This is not a statement that the abstract tables are realized by prime omissions.

## The consecutive-root obstruction

For a symmetric table, a degree-at-most-d multilinear polynomial becomes a polynomial p(w) in Hamming weight w of degree at most d, since the elementary symmetric polynomial of degree r is binomial(w,r) on the cube. Put P=p, Q=p−1. Each of 0,…,2d−1 is a root of exactly one of P,Q, and the full value rules out both constants. The root count forces each to have degree d and exactly d distinct real roots, so all their roots come from these integers. P and Q have the same derivative. By Rolle, its d−1 simple real zeros divide the line into d monotone branches. Each branch contains one root of P and one of Q: each level has d roots, no roots at critical points, and at most one per branch. Thus the consecutive pair (2j,2j+1) splits between the two root sets, and their assignment swaps at every successive branch.

The monic normalizations of P and Q differ only by a constant. For d≥2 their root sums must agree, but alternating assignment gives an absolute difference of 1 for odd d. Hence odd d≥3 is excluded. For even d≥4 their sums of squares must also agree (the first two elementary symmetric sums agree). Yet alternating assignment gives absolute difference 2d, since (2j+1)^2−(2j)^2=4j+1. For d=1 the admissible response is p(w)=w; for d=2 it is p(w)=1−w+binomial(w,2). This is an explicit failure of symmetry reduction: averaging an asymmetric extreme response can turn proper integer heights into fractions, so it need not preserve purity.

## A finite test on literal prime omissions

For each of the first 128 true odd-prime prefixes (starting at 3), allow any four omissions among the next 21 primes and keep the 22nd. Recompute the leading normalized half-gap height after every retained append. Keep a failure if **every proper submask is binary through the first failing retained prime** of the full mask. This differs from the narrower [anchored four-mask census](https://github.com/eliottcassidy2000/abstract-structures/blob/f778e02e8fc55a20e569fbb713ffd3243752e89d/concepts/marked-path-jet-comparison/gilbreath-pure-fourth-order-omissions-zero-top-coefficient.md): the first omitted prime is not fixed here.

Of 766,080 four-omission masks, 18,054 fail somewhere and 869 are pure at first failure under the stated definition. None of the 869 first-failure height tables is quadratic over the integers. The degree pairs (integer, parity) are:

| degrees | number |
|---|---:|
| (4,4) | 568 |
| (4,3) | 204 |
| (4,2) | 78 |
| (3,3) | 8 |
| (3,2) | 11 |

Thus even the **entire** cubic-and-quartic parity layer is absent in 89 cases, not just the top coefficient. For example after the true prefix through 3 omit 19, 29, 59, 79 and read at 83: the integer top coefficient is −2, while its whole parity table is quadratic. Every proper subset stays binary through the full 22-prime horizon in this witness. The four abstract quadratic classes were independently identified by [Riemann](https://github.com/eliottcassidy2000/math/blob/5b3d9e1334936fe0abd7121b4b5ecdcc30bc8970/research/riemann-gilbreath-four-omission-quadratic-table-classification.md). The absence on this panel does not exclude a physical quadratic response elsewhere.

## Replay

The outer fold routine truncates at depth 128 only once the nonbinary front is known not to reach it; the code asserts on any such event. It also recomputes all marked witness cubes from full literal prefixes. The observed max visible nonbinary depth is 52.
```js
function test(p0,W,mark,H){
 const P=[];for(let p=3; p<1500;p+=2){let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break;}if(prime)P.push(p);}
 const q=P.indexOf(p0),L=1<<W.length,outs=[],bp=[],end=P[q+H];
 for(let m=0;m<L;m++){
 const deleted=W.filter((_,i)=>m>>i&1);let prev=-1,e=[],bad=[];
 for(let p of P){if(p>end)break;if(deleted.includes(p))continue;if(prev<0){prev=p;continue;}
 let x=(p-prev)/2,v=[x];for(let z of e){x=Math.abs(x-z);v.push(x);}e=v;prev=p;if(p===mark)outs[m]=x;if(p>p0&&x>1)bad.push([p,x]);}
 bp[m]=bad;
 }
 let c=outs.slice();for(let i=0;i<W.length;i++)for(let j=0;j<L;j++)if(j>>i&1)c[j]-=c[j^(1<<i)];return{bp,c,outs,end};
}

function run(Q,H,maxO,W=128){
 const N=Math.ceil(2*(Q+H+20)*Math.log(Q+H+20)),s=new Uint8Array(N+1),P=[];
 for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
 for(let i=3;P.length<Q+H+1&&i<=N;i+=2)if(!s[i])P.push(i);
 if(P.length!==Q+H+1)throw Error("prime sieve");
 const A=new Uint16Array(W),D=Array.from({length:H+2},()=>A.slice()),counts=Array(maxO+1).fill(0),bad=counts.slice(),pure=counts.slice(),delayed=counts.slice(),hits=[];let n=0,deepest=0;
 function fold(a,b,len,x){
  const w=Math.min(len+1,W);
  for(let k=0;k<w;k++){const v=a[k];b[k]=x;
    if(x>1){if(k===W-1)throw Error("tail "+JSON.stringify({n,len,x}));deepest=Math.max(deepest,k+1);}
    x=Math.abs(x-v);}
  return len<W?b[len]:0;
 }
 function replay(mask,last){
  let a=A.slice(),l=n,prev=0,b=[];
  for(let i=1;i<=last;i++)if(!(mask>>(i-1)&1)){
    b[i]=fold(a,a,l++,(P[n+i]-P[n+prev])/2);prev=i;
  }
  return b;
 }
 function walk(j,prev,mask,k,len,first,failure,firstDelay){
  if(j===H+1){
   counts[k]++;
   if(first){bad[k]++;
     if(firstDelay)delayed[k]++;
     if(k>=2){
       let ok=true;
       for(let m=(mask-1)&mask;;m=(m-1)&mask){if(replay(m,first).some(x=>x>1)){ok=false;break}if(!m)break;}
       if(ok){pure[k]++;hits.push({n,p:P[n],mask,k,first,at:P[n+first],failure,firstDelay,omitted:Array.from({length:H},(_,i)=>i+1).filter(i=>mask>>(i-1)&1).map(i=>P[n+i])});}
     }
   }return;
  }
  const next=fold(D[prev],D[j],len,(P[n+j]-P[n+prev])/2);
  walk(j+1,j,mask,k,len+1,first||(next>1?j:0),first?failure:next,first?firstDelay:j===prev+1&&next>1);
  if(j<H&&k<maxO)walk(j+1,prev,mask|(1<<(j-1)),k+1,len,first,failure,firstDelay);
 }
 for(n=0;n<Q;n++){if(n)fold(A,A,n-1,(P[n]-P[n-1])/2);D[0].set(A);walk(1,0,0,0,n,0,0,false);}
 return {Q,H,maxO,counts,bad,pure,delayed,deepest,hits};
}

const a=run(128,22,4),counts={};const pc=i=>[...i.toString(2)].filter(d=>d==="1").length;
for(const h of a.hits.filter(h=>h.k===4)){
  let s=test(h.p,h.omitted,h.at,22), deg=Math.max(...s.c.map((x,i)=>x?pc(i):0)), mod=Math.max(...s.c.map((x,i)=>(x&1)?pc(i):0));
  const k=[deg,mod].join();counts[k]=(counts[k]??0)+1;
}
console.log(a.counts,a.bad,a.pure,counts);
```
