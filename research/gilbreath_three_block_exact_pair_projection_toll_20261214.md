# Exact pair projections with legal three-block masks certify 2,155 prime tolls

For cones of at least **32,792** consecutive odd-prime half-gaps, every backward route ending among the newest **nine** gaps pays at least **2,155** odd skipped siblings. In particular an even first orange arrival with last earlier black depth at most eight needs a source prime gap of at least **4,314** in that band. This is a verified fixed-collar lower bound, not a growing-collar or global prime-gap theorem.

The two inputs are the [exact two-word price](https://github.com/eliottcassidy2000/abstract-structures/blob/4da8e68fe7b1ff38cb0266445a61aa47631aa3c0/cards/marked-ray-escape/gilbreath-two-block-joint-pulse-price.md) and the [three-block Lucas order-profile method](https://github.com/eliottcassidy2000/math/blob/8bf29d3f47a29a58aec80665c92fa74a29382a8c/research/gilbreath_three_block_lucas_order_profile_toll_20261214.md). Here the reads are rank-two projections rather than seven single XORs. Keep the same low gate in both coordinates of each projection, and also keep which two-coordinate occupancy masks are physically possible.

## Project each time profile, preserving its shared gate

For \(h=H\bmod4\) let \(T_h\subset\mathbb F_2^3\setminus\{0\}\) be the allowed superset of presence profiles from the three-block order proof. At fixed \(h\) and each \(k\ne0\), project the observed three words along the line spanned by \(k\) to a pair of words. Choose any two independent row vectors in \(k^\perp\) to do so. The projected generator for a physical pulse is \(g\) in exactly the coordinates marked by the projected profile, with one shared low gate \(g\). Compute its pair distance \(b_k\) in the dictionary with these allowable projected profiles. If all three nonzero types occur, use the breadth-first two-word replay. If two independent types occur, express the pair in that basis and add the two exact single-word costs. Each of the four high models in this replay has one of these two cases in every projection.

For a slot with \(Z\) pulses of nonzero observed presence and \(n_k\) of type \(k\), this gives \(Z-n_k\ge b_k\), where \(n_k=0\) for \(k\notin T_h\). Sum over \(k\in T_h\), knowing \(\sum n_k=Z\), and use the individual tests on kernels outside \(T_h\):
\[
 Z\ \ge\ \max\left(
 \left\lceil\frac{\sum_{k\in T_h} b_k}{|T_h|-1}\right\rceil,\
 \max_{k\notin T_h}b_k
 \right).
\]
This is a lower bound built from exact pair distances. It is not an assertion that their joint minimum is the exact three-word distance. Each projected proof charges precisely pulses outside its kernel. The unrestricted three-block version uses all seven kernels and divisor six. Neither computes a triangle shortcut in the original fold; the relaxation only controls actual pulse occupancy.

## Actual-prime certificate

Use \(P=16,\ M=512,\ r=8\), and all eight available reflected low addresses. There are 50 nonzero low gates. For each possible \((s,w)\) sum the slot lower bounds in each common high class, then minimize over the four high classes and over \((s,w)\). On the exact same three-block reads the minimum price is **1,798** from seven scalar projections, **1,990** from unrestricted pair projections, and **2,164** after keeping the Lucas order constraint in the pair projections. The minimizing ordered candidate is \((s,w)=(12,438)\), with high-class totals \((2180,2164,2467,2204)\). The first **32,784** prime signs are used. Subtract the nine-pulse retarded-synthesis allowance to obtain **2,155**; add eight for the valid cone prefix threshold. As in the two-block result, a surviving source half-gap has height at least the toll plus two.

The archive reminder is [minimum-cut overlap on the physical tournament board](https://github.com/eliottcassidy2000/math/blob/22a0ab933f3c9a93e5d87f20b6da93000729c1d3/research/gilbreath_depth_three_four_quadratic_marks_localized_two_jumps_20261214.md): separately feasible projections need not share a legal full state. Here the loss can be measured directly on consecutive-prime data, but no proof controls last-black depths growing with cone length.

## Standalone replay

~~~js
function pairTables(bank,W){
 const L=1<<W,D=new Int16Array(L*L).fill(-1),Q=new Uint32Array(L*L), G=[...bank].flatMap(g=>[g,g*L,g*(L+1)]);
 D[0]=0;for(let i=0,n=1;i<n;i++)for(let g of G){const j=Q[i]^g;if(D[j]<0){D[j]=D[Q[i]]+1;Q[n++]=j;}}
 if(D.includes(-1))throw Error('bad bank');
 const bit=x=>((x&1)+(x>>1&1)+(x>>2&1))%2;
 const planes=Array.from({length:7},(_,i)=>[1,2,3,4,5,6,7].filter(k=>!bit(k&(i+1))).slice(0,2));
 const allowed=Array.from({length:4},(_,h)=>{const aa=[0,1,2].map(i=>(h-i+4)%4);
 return [1,2,3,4,5,6,7].filter(m=>aa.every((a,i)=>aa.every((b,j)=>i===j||(i>h)!==(j>h)||(a&b)!==a||!(m>>i&1)||(m>>j&1))));});
 const mode=allowed.map(T=>planes.map(([r,s])=>{let a=new Set(T.map(t=>bit(r&t)+2*bit(s&t))); if([1,2,3].filter(i=>a.has(i)).length<2)throw Error('unexpected rank');
 return [1,2,3].find(i=>!a.has(i))??0;}));
 return {pair:(a,b)=>D[a+L*b],single:D.slice(0,L),planes,allowed,mode};
}
function gate(P,M,r,q){
const N=P*(4*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);
for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
let n=0;for(let p=3;p<=lim&&n<N;p+=2)if(!z[p>>1])a[n++]=(p>>1)&1;if(n!==N)throw Error('short sieve');
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=4*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;
 if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;
 const h=v.toString(16).padStart(M/4,'0'),u=new Uint32Array(M/32);
 for(let j=0;j<u.length;j++)u[j]=parseInt(h.slice(h.length-(j+1)*8,h.length-j*8),16); C[y].push(u);}}}

const K=[0,...Array.from({length:P-r-1},(_,j)=>r+1+j)];
const X=Array.from({length:q},(_,j)=>K[Math.floor((j+.5)*K.length/q)]);
const one=new Set([0]);for(let e=1;e<=r+1;e++)for(let j=0;j<P;j++){let b=0;for(let l=0;l<q;l++)if((((X[l]-e)&(P-1))&j)===j)b|=1<<l;one.add(b);}
const two=new Set(one),Q=[...one];for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)two.add(Q[i]^Q[j]);
const cost=x=>x===0?0:one.has(x)?1:two.has(x)?2:3;
const bnk=pairTables(one,q); let u=20*M,at=null, uv=20*M, uz=20*M; const out=Array.from({length:3},()=>new Uint32Array(M));
for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
 out.forEach(x=>x.fill(0));
 for(let l=0;l<q;l++){const y=(s-X[l]+P)%P,off=1+Math.floor((s-y-1)/P);
  if(Math.floor((s-y-r-1)/P)!==off-1)throw Error("borrow");
  for(let f=0;f<3;f++){const col=C[y][w+off+f*M];
   for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[f][32*j+31-Math.clz32(b&-b)]|=1<<l;}
 }
 let scores=[0,0,0,0], generic=0,free=0;
 for(let j=0;j<M;j++){const a=out[0][j],b=out[1][j],d=out[2][j],v=[0,a,b,a^b,d,a^d,b^d,a^b^d];
 const all=bnk.planes.map(x=>bnk.pair(v[x[0]],v[x[1]]));
 free+=Math.ceil(all.reduce((a,b)=>a+b,0)/6);
 generic+=Math.ceil(v.slice(1).reduce((a,b)=>a+cost(b),0)/4);
 for(let h=0;h<4;h++){let sum=0,top=0,n=bnk.allowed[h].length;
  for(let k=1;k<=7;k++){let [x,y]=bnk.planes[k-1],q=bnk.mode[h][k-1], A=v[x],B=v[y];
   const d=q===0?all[k-1]:q===1?bnk.single[A]+bnk.single[A^B]:q===2?bnk.single[B]+bnk.single[A^B]:bnk.single[A]+bnk.single[B];
   if(bnk.allowed[h].includes(k))sum+=d;else top=Math.max(top,d);
  }
  scores[h]+=Math.max(top,Math.ceil(sum/(n-1)));
 }}
 const c=Math.min(...scores);if(c<u){u=c;at=[s,w,scores];}if(generic<uv)uv=generic;if(free<uz)uz=free;
}
return {P,M,r,q,N,u,uv,uz,at,toll:u-r-1,one:one.size,two:two.size};
}
const result=gate(16,512,8,8);
if(result.N!==32784||result.u!==2164||result.uv!==1798||result.uz!==1990||result.at[0]!==12||result.at[1]!==438||result.toll!==2155)throw Error(JSON.stringify(result));
console.log(result);
~~~
