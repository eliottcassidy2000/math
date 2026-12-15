# At most four keys for equal nonzero centered guards

Extend the [one-bit apex-union theorem with zero guards](https://github.com/eliottcassidy2000/math/blob/47e780b74d5016f29a516ced248743436a632829/research/gilbreath_zero_middle_eight_keys_and_unbounded_conditional_20261215.md). Both outer centered screens pin the same value c, not assumed zero. Keep positive-middle branches exact. On the zero-middle branch, use at most four keys: remember the side of c, then the lower or upper half of the surviving distances on that side. This preserves the final union, not its individual zero fiber. When only one side occurs, it uses at most two keys.

**Proof.** On the zero branch the interior values agree at t and the side/arm values all equal |t−c|. On each side separately the set C of these values is a finite arithmetic progression: all constraints are intersections of arithmetic progressions with intervals, and reflection about the guard on the lower side is affine. Put m=min C, M=max C. If pooling within a half newly proposes h>0 that passes the final screen, then h≤(M−m)/2 and is a multiple of the step of C. Therefore M,M−h,M−2h are in C. Choose the genuine interior heights c±M and c±(M−h), with the common sign for that class. They pass both interior screens by membership in the original zero fiber, their side folds have distances M and M−h, and their outgoing arms M−h and M−2h pass by the same membership. The middle first-fold screen accepts h: its modulus g divides both inner centered moduli (its raw window contains both), and differences of the surviving interior labels are multiples of 2g. Its raw range also dominates the span of the interior labels, and hence h. Its normalized parity is even because it accepts zero. If g=0 there are no distinct labels in the same class. The exact positive-middle union thus already contains h. Separate the two sides with distinct keys to avoid cross-sign pooling. The proof says nothing about a sharp universal key count for nonzero guards.

**Replay.** Consecutive odd primes below 100,000, lower centered depths 1–24: 450 equal-singleton guard cases with a feasible zero branch, 389 with positive guard, and 23 with both side classes under the convention t=c belongs to the upper side. Exactly 597 ordered same-class pooled pairs were tested, with no spurious apex. The infinite prime-height question is unchanged.

~~~js
const N=100000, mark=new Uint8Array(N), primes=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)primes.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1;}
const z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){let a=z.slice(i,i+t+1),G=a.reduce((g,v)=>gcd(g,v-a[0]),0),b=a.reduce((u,v,j)=>(j&t)===j?u^v:u,0);if(!G)return [0];let ret=[];for(let v=(b&(G&-G))?G:0;v<=Math.max(...a)-Math.min(...a);v+=2*G)ret.push(v);return ret;}

let cases=0,positive=0,check=0,cross=[];
for(let t=1;t<=24;t++)for(let i=0;i+t+3<z.length;i++){
const A=S(t,i),E=S(t,i+3);if(A.length!==1||String(A)!==String(E))continue;
const c=A[0], B=S(t,i+1), C=S(t,i+2), l=S(t+1,i),m=S(t+1,i+1),r=S(t+1,i+2),L=S(t+2,i),R=S(t+2,i+1),F=S(t+3,i);
if(!m.includes(0)||!F.includes(0))continue;
const labels=[[],[]], J=new Set();
for(const x of B)for(const y of C){let a=Math.abs(x-c),b=Math.abs(y-c),d=Math.abs(x-y),u=Math.abs(a-d),v=Math.abs(b-d),h=Math.abs(u-v);
if(!l.includes(a)||!r.includes(b)||!m.includes(d)||!L.includes(u)||!R.includes(v)||!F.includes(h))continue;
J.add(h);if(!d)labels[+(x>=c)].push(a);
}
if(!labels.some(s=>s.length))continue;cases++;if(c)positive++;
if(labels.every(x=>x.length))cross.push([t,i,c,labels]);for(let s of labels){if(!s.length)continue;let mid=(Math.min(...s)+Math.max(...s))/2;for(let x of s)for(let y of s)if((x<=mid)===(y<=mid)){let h=Math.abs(x-y);if(F.includes(h)&&!J.has(h))throw Error([t,i,c,s,h]);check++;}}
}
console.log({cases,positive,check,cross:cross.slice(0,2),crossCount:cross.length});
~~~
