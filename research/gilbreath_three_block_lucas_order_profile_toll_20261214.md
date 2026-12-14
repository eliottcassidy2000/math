# Three-block Lucas order profiles strengthen the actual prime toll

**Verified fixed-band certificate.** With at least **65,631** odd-prime half-gaps in the cone, a backward route ending at any of the newest **32** gaps pays at least **1,756** odd skipped siblings. An even first orange arrival whose last earlier black depth is at most 31 therefore needs a full prime gap of at least **3,516** in those 32 gaps. This is a fixed collar, not a growing last-black estimate.

Inherit the synthesis and borrow alignment of the [two-block XOR price](https://github.com/eliottcassidy2000/math/blob/c5fec7e7a2d1b5223a3973a9f9449b8fe2f4eb20/research/gilbreath_two_block_lucas_xor_toll_certificate_20261214.md). That proof already gives the all-projection average for any number of blocks. The new input here is that even after allowing every low gate, the **high time-block labels are not freely interchangeable**. As in the [physical tournament distortion test](https://github.com/eliottcassidy2000/math/blob/593114a657870a5801bf0f823a287d69bc8f1e0c/research/gilbreath_depth_three_physical_metric_tournament_distortion_20261214.md), treating addresses as a full cube admits switches that the physical rule cannot make. Here the obstruction is an exact Lucas bit inclusion, not a graph metric transfer.

## Three blocks with a common, unknown high phase

Use the same \(P=64\), terminal width \(r+1=32\), and 30 fixed phase addresses as the earlier certificate. In the first \(4M\) aligned time steps there are three consecutive full common blocks of length \(M\), for an unknown common \(w\in[0,M]\). Let their high Lucas integers be \(H,H-1,H-2\). As before the Pascal inversion assigns each pulse a common slot and one common gate vector \(g\) in each occupied block. If the high submask of the pulse is \(j\), its presence at block \(i\) is the bit \({\bf1}_{j\subseteq H-i}\). Write this three-bit mask as \(m\).

For any two block addresses in the same high quotient on division by 4, a submask relation between their two low bits is a submask relation between the full addresses. Thus whenever \(H-i\subseteq H-j\) is forced by their two low bits and equal high quotient, \(m_i=1\) forces \(m_j=1\). For a fixed \(h=H\bmod4\), use the superset of all possible masks obtained by imposing *only* these forced implications. Concretely, positions \(i,j\) have equal high quotient iff both are at most \(h\) or both are greater than \(h\), and their low values are \((h-i)\bmod4\) and \((h-j)\bmod4\). When \(h=3\), the two lower addresses are both submasks of the first. When \(h=2\), the last address is a submask of both others. The other two cases each retain the inclusion for their adjacent same-quotient pair. Any additional constraint among unequal high quotients is intentionally ignored.

## Exact integer lower bound from the seven reads

For the three observed gate words \(v_0,v_1,v_2\) at a slot let \(c_\alpha\in\{0,1,2,3\}\) be the one-block dictionary cost (capped at three) of the XOR with binary mask \(\alpha\ne0\). In the proposed high class \(h\), let \(n_m\) count pulses by nonzero presence type \(m\). Every physical count satisfies
\[
 \sum_{m:\,\alpha\cdot m=1}n_m\ge c_\alpha
 \quad(\alpha\ne0).
\]
Minimize \(\sum_m n_m\) over these seven inequalities and the allowed mask types. This is an **exact small covering relaxation**, not the exact joint word cost. Each variable can be capped at three *for this relaxation*: any constraint using a removed excess still receives at least three from that type alone. Compute the 4^7 table by enumerating bounded multiplicities, recording the best cost for the capped coverage profile, then taking suffix minima in each of the seven coordinates. Thus the evaluator incorporates all the projection costs without counting one pulse as multiple physical payments. The unrestricted averaging formula is a lower bound from the very same inequalities, and with no mask constraints it can be weaker.

At each candidate \((s,w)\), **sum over slots before minimizing over \(h\)**. The unknown high phase is the same in every slot, not chosen independently by slot. Then minimize over the original borrow and alignment pair. On the first 65,600 odd-prime sign labels with \(M=256\), the exact minimum is **1,788** at \((s,w)=(0,211)\), with the four high-phase totals \((1788,1788,2044,1788)\). On the same three-block reads, averaging the seven prices and rounding gives minimum **1,532**. This comparison uses the identical prime prefix and dictionary; the 256-point gain is from the allowed profiles and integer joint pricing. The retarded synthesis allows at most \(H_{\rm toll}+r+1\) pulses, giving the bounds stated above. All reads are within the valid prefix once \(n\ge65,600+31\).

## Replay

Append nothing: the following is a standalone adaptation of [the two-block replay](https://github.com/eliottcassidy2000/math/blob/5ccd9a1d4b64968528bc9dcc3aa5bd24206570c7/research/gilbreath_two_block_lucas_xor_toll_replay_20261214.mjs). It sieves the actual signs, constructs the two-gate lookup, and exhausts alignments. The two-gate words form a set of size 258,298. No pulse legality beyond the stated relaxed conditions is claimed.
~~~js
function tables(){
 const T=[];
 for(let h=0;h<4;h++){
  const A=new Int8Array(16384).fill(99), aa=[0,1,2].map(i=>(h-i+4)%4);
  const ps=Array.from({length:7},(_,i)=>i+1).filter(m=>aa.every((a,i)=>aa.every((b,j)=>i===j||(i>h)!==(j>h)||(a&b)!==a||!(m>>i&1)||(m>>j&1))));
  const hits=ps.map(x=>Array.from({length:7},(_,j)=>((x&(j+1)).toString(2).match(/1/g)?.length??0)%2));
  function go(i,k,c){if(i===ps.length){let z=c.reduce((a,b,j)=>a+(b<<(2*j)),0);A[z]=Math.min(A[z],k);return;}for(let j=0;j<=3;j++)go(i+1,k+j,c.map((v,a)=>Math.min(3,v+j*hits[i][a])));}
  go(0,0,Array(7).fill(0));
  for(let i=0;i<7;i++)for(let z=16383;z>=0;z--)if((z>>(2*i)&3)!==3)A[z]=Math.min(A[z],A[z+(1<<(2*i))]);T.push(A);
 }return T;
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
const tab=tables(); let u=12*M,at=null, uv=12*M; const out=Array.from({length:3},()=>new Uint32Array(M));
for(let s=0;s<P;s++)for(let w=0;w<=M;w++){
 out.forEach(x=>x.fill(0));
 for(let l=0;l<q;l++){const y=(s-X[l]+P)%P,off=1+Math.floor((s-y-1)/P);
  if(Math.floor((s-y-r-1)/P)!==off-1)throw Error("borrow");
  for(let f=0;f<3;f++){const col=C[y][w+off+f*M];
   for(let j=0;j<col.length;j++)for(let b=col[j];b;b&=b-1)out[f][32*j+31-Math.clz32(b&-b)]|=1<<l;}
 }
 let scores=[0,0,0,0], generic=0;for(let j=0;j<M;j++){const a=out[0][j],b=out[1][j],d=out[2][j], v=[a,b,a^b,d,a^d,b^d,a^b^d].map(cost);let code=v.reduce((s,x,k)=>s+(x<<(2*k)),0);for(let t=0;t<4;t++)scores[t]+=tab[t][code];generic+=Math.ceil(v.reduce((s,x)=>s+x,0)/4);}
 const c=Math.min(...scores);if(c<u){u=c;at=[s,w,scores];}if(generic<uv)uv=generic;
}
return {P,M,r,q,N,u,uv,at,toll:u-r-1,one:one.size,two:two.size};
}
const answer=gate(64,256,31,30);
if(answer.N!==65600||answer.u!==1788||answer.uv!==1532||answer.at[0]!==0||answer.at[1]!==211||answer.toll!==1756) throw Error(JSON.stringify(answer));
console.log(answer);
~~~
