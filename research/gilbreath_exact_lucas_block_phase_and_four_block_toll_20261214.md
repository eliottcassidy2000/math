# Exact phase law for consecutive Lucas blocks

This starts from the [atlas joint pulse rule](https://github.com/eliottcassidy2000/abstract-structures/blob/4da8e68fe7b1ff38cb0266445a61aa47631aa3c0/cards/marked-ray-escape/gilbreath-two-block-joint-pulse-price.md) and the [three-block ordered covering price](https://github.com/eliottcassidy2000/math/blob/8bf29d3f47a29a58aec80665c92fa74a29382a8c/research/gilbreath_three_block_lucas_order_profile_toll_20261214.md). The atlas guards that impose pairwise implication do not yet describe all legal occupancies.

## Sharp phase law

For k≥2 consecutive nonnegative high Lucas arguments H,H−1,…,H−k+1, let an occupancy be the vector with bit i equal to 1 exactly when the same binary gate j is a submask of H−i. The set of **nonempty** occupancies has period B, the least power of two at least 2(k−1), as a function of H. No smaller dyadic phase always determines it. In particular all possible occupancies at phase h can be read using the single representative H=B+h.

Proof: Every bit position of the arguments gives a column of k Boolean digits. Occupancies are intersections of these columns (including the full set, from j=0). Write H=qB+h. If the window does not cross a B-boundary, high columns are constant; discard the zero column, which only produces the empty occupancy. If it crosses, split the word into the leading group of quotient q and the trailing group of quotient q−1. High columns can only be constant or exactly one of these two groups. The leading-group column always occurs: the least significant set bit of q is unset in q−1. For the trailing group, the two low chunks have values respectively below and at least B/2: h≤k−2<B/2 and the smallest trailing residue is ≥B−(k−1)≥B/2. Thus the B/2-bit already supplies the trailing-group column. The entire intersection family is consequently determined by h. The q in a crossing is positive because all k arguments are nonnegative.

For sharpness let b=B/2. We have b≥k−1 but b<2(k−1). Compare H=b and H=2b, with the same phase modulo b. The trailing low chunk [b−k+1,b−1] has bitwise AND zero: if b>1 it contains both b/2−1 and b/2; if b=1 it is {0}. Hence no nonzero low selector hits every trailing argument. For H=b the trailing high digits are 0, so the trailing group alone is unattainable. For H=2b the trailing high quotient is 1 and the leading quotient is 2, so the least high bit selects the trailing group exactly. This rejects phase b and hence every smaller dyadic phase.

There is also a direct support test for ANY list (not necessarily consecutive). For each proposed nonempty support S, let m be the bitwise AND of its arguments. The support is legal iff no argument outside S contains m as a submask. Indeed m itself is the strongest possible selector hitting all of S. This is an intersection implication, not just a pairwise order condition.

For k=3 the exact positive bitmask banks by H mod 4 are {1,2,6,7}, {1,3,4,5,7}, {1,2,7}, {1,3,5,7}. Earlier pairwise tests also let mask 3 through phases 0 and 2, but simultaneous hits on the first two arguments in either phase force a hit on the third. Keeping the exact banks raises two phase scores at the old minimizing alignment (0,211) from (1788,1788,2044,1788) to (2044,1788,2300,1788). The global three-block minimum does not change: other phases still give 1788.

## Pricing actual prime data with four blocks

Use four full M=256 aligned blocks inside the first 5M high rows. Keep P=64, r=31 and the previous 30 reflected low reads, taking the actual prefix of N=P(5M+1)=81,984 odd-prime sign labels. For each common high phase h mod 8 compute its exact mask bank by H=8+h. For each slot and every nonzero contrast a in four binary dimensions, compute c(a), the cost of the XOR of the selected low read vectors, capped at three (matches zero, one or two gates; otherwise three). A pulse of type m contributes to the contrast only when the binary dot product a·m is one. Minimize the total number of pulses subject to the fifteen associated covering inequalities. No multiplicity need exceed three in this integer relaxation: truncate any larger multiplicity to three, and each inequality it contributed to still has at least three terms from that type alone. The replay enumerates those capped profiles and checks comparison against all fifteen costs. It then sums over the 256 slots **before** minimizing over the shared high phase. This is an exact *covering price*, not an exact shortest synthesis using a common low gate, and it permits every high occupancy in the phase even if a particular physical route cannot use it.

**Exact replay result:** the minimum price is **2,297** at (s,w)=(25,174), with eight phase totals (2297,2555,2303,3067,2297,2555,2303,3067). The unrestricted fifteen-projection averaging minimum is 1,536 on the **same four-block prime prefix**. The inherited retarded synthesis permits at most H_toll+r+1 pulses, so from 82,015 half-gaps onward every route to the newest 32 has at least **2,265 odd skipped siblings**. In particular an even first orange arrival with last earlier black depth ≤31 would require a full prime gap of at least **4,534** in those 32 gaps. This remains a finite-collar result, not an estimate uniform in a growing entry depth and not a proof of Gilbreath.

The structural analogy to a tournament code is precise only at the level of retained state: a Boolean address labels a read, while the admissible joint addresses lie in the intersection family generated by physical bit columns. Remembering pairwise order alone is not sufficient; a common gate supplies the higher-arity AND relation. The bank phase is an exact finite factor of the parity read, not a realization of an absolute shtuka or of arbitrary Hamilton-path counts.

## Standalone exact replay (JavaScript)

~~~js
function tables(k){
 const B=2**Math.ceil(Math.log2(2*(k-1))), K=(1<<k)-1;
 const par=x=>{x^=x>>>2;x^=x>>>1;return x&1;};
 return Array.from({length:B},(_,h)=>{
  const H=B+h, masks=new Set();
  for(let j=0;j<=H;j++){let m=0;for(let i=0;i<k;i++)if((j&(H-i))===j)m|=1<<i;if(m)masks.add(m);}
  const hits=[...masks].map(m=>Array.from({length:K},(_,a)=>par(m&(a+1))));
  const by=Array.from({length:3*k+1},()=>new Map());
  let base=3*k;const all=(1<<K)-1;
  function go(i,n,c){if(n>base)return;if(i===hits.length){
   let x=0,y=0,z=0;for(let j=0;j<K;j++){if(c[j]>=1)x|=1<<j;if(c[j]>=2)y|=1<<j;if(c[j]>=3)z|=1<<j;}
   if(z===all)base=Math.min(base,n);
   by[n].set(x+y*32768+z*1073741824,[x,y,z]);return;}
   for(let d=0;d<=3;d++)go(i+1,n+d,c.map((v,j)=>v+d*hits[i][j]));}
  go(0,0,Array(K).fill(0));
  const lists=by.map(m=>[...m.values()]),memo=new Map();
  return [base,(x,y,z)=>{if(z===all)return base;
   const key=x+y*32768+z*1073741824;
   if(memo.has(key))return memo.get(key);
   let n=0;
   outer:for(;n<base;n++)for(const [a,b,c] of lists[n])if((x&a)===x&&(y&b)===y&&(z&c)===z)break outer;
   memo.set(key,n);return n;}];
 });
}
function gate(P,M,r,q,k){
const N=P*((k+1)*M+1),lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((lim>>1)+1),a=new Uint8Array(N);
for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
let n=0;for(let p=3;p<=lim&&n<N;p+=2)if(!z[p>>1])a[n++]=(p>>1)&1;if(n!==N)throw Error('short sieve');
const mask=(1n<<BigInt(M))-1n,C=Array.from({length:P},()=>[]);
for(let y=0;y<P;y++){let x=0n;for(let t=0;t<=(k+1)*M;t++){x=((x<<1n)|BigInt(a[t*P+y]))&mask;
 if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&mask;
 const h=v.toString(16).padStart(M/4,'0'),u=new Uint32Array(M/32);
 for(let j=0;j<u.length;j++)u[j]=parseInt(h.slice(h.length-(j+1)*8,h.length-j*8),16); C[y].push(u);}}}

const K=[0,...Array.from({length:P-r-1},(_,j)=>r+1+j)];
const X=Array.from({length:q},(_,j)=>K[Math.floor((j+.5)*K.length/q)]);
const one=new Set([0]);for(let e=1;e<=r+1;e++)for(let j=0;j<P;j++){let b=0;for(let l=0;l<q;l++)if((((X[l]-e)&(P-1))&j)===j)b|=1<<l;one.add(b);}
const two=new Set(one),Q=[...one];for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++)two.add(Q[i]^Q[j]);
const cost=x=>x===0?0:one.has(x)?1:two.has(x)?2:3;
const tab=tables(k); let u=100*M,at=null, uv=100*M; const out=Array.from({length:k},()=>new Uint32Array(M));
for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
 out.forEach(x=>x.fill(0));
 for(let l=0;l<q;l++){const y=(s-X[l]+P)%P,off=1+Math.floor((s-y-1)/P);
  if(Math.floor((s-y-r-1)/P)!==off-1)throw Error("borrow");
  for(let f=0;f<k;f++){const col=C[y][w+off+f*M];
   for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[f][32*j+31-Math.clz32(b&-b)]|=1<<l;}
 }
 let scores=tab.map(()=>0), generic=0;const combo=new Uint32Array(1<<k);
 for(let j=0;j<M;j++){let x=0,y=0,z=0,sum=0;for(let a=1;a<(1<<k);a++){const b=a&-a;combo[a]=combo[a^b]^out[31-Math.clz32(b)][j];const p=cost(combo[a]);sum+=p;if(p>=1)x|=1<<(a-1);if(p>=2)y|=1<<(a-1);if(p>=3)z|=1<<(a-1);}
 for(let h=0;h<tab.length;h++)scores[h]+=tab[h][1](x,y,z);
 generic+=Math.ceil(sum/(1<<(k-1)));}
 const c=Math.min(...scores);if(c<u){u=c;at=[s,w,scores];}if(generic<uv)uv=generic;
}
return {P,M,r,q,N,u,uv,at,base:tab.map(t=>t[0]),toll:u-r-1,one:one.size,two:two.size};
}

const r=gate(64,256,31,30,4);
if(r.N!==81984||r.u!==2297||r.uv!==1536||r.at[0]!==25||r.at[1]!==174||r.toll!==2265||String(r.at[2])!=='2297,2555,2303,3067,2297,2555,2303,3067')throw Error(JSON.stringify(r));
console.log(r);
~~~
