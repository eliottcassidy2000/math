# Two residue tracks modulo 3 recover the raw tape from the row-110 parity seed

On the first **262,144** consecutive prime half-gaps after 3, the named row-110 **parity word**, the two-value raw bins **{1,2}, {3,4}, {5,6}, …**, and avoidance of multiples of 3 suffice to identify the entire raw tape. No individual raw parity, exact magnitude, right endpoint, or extra prime position is supplied. The only anchored value is the initial prime 3. This is a finite inverse result **conditional on having the seed parity word**, not a way to certify that word from scratch. It makes no assumption that relaxed completions are prime beyond two short mod-3 tests.

## Decode from the coarse data, not the hidden prime gaps

Write p_j for the position before half-gap j, so p_0=3. In a raw bin exactly one member has each parity. Given the seed parity, take the first 110 raw parity bits to be zero and use the Pascal recurrence to obtain a particular solution u. Its parity picks a baseline member of every bin; the resulting baseline need not have prime positions. Every other compatible parity tape differs from u by a 128-periodic flip word. This follows because (1+S_shift)^110 divides 1+S_shift^128 over F₂, and the order-110 recurrence with unit end terms extends any finite matching tape uniquely. For the next step allow **all** 128-bit flip words, without even imposing the 18 linear tests at that period.

Compare block 0 and block 29, each of length 128 gaps. At phase j use the same flip bit in both blocks, retaining the current reconstructed residue pair mod 3. The first track starts at residue zero (the anchor 3); the second track starts freely at either 1 or 2, since its starting prime is greater than 3. At each position add twice the chosen half-gap in each track and discard transitions that land at zero on either track. Positive half-gaps ensure every tested position is greater than 3, so no exception is needed there. No residue or integer value at the second block's anchor is read. The two tracks need not meet, and no endpoint or consistency between the tracks after their 128 steps is imposed. Thus this automaton overestimates, rather than understates, what completions are possible.

A state remembers its residue pair and up to two distinct compatible flip prefixes. Keeping only two is exact for uniqueness: all continuations depend on the residue pair and phase only, and appending the same suffix preserves distinctness. The decoder finds **one** surviving flip word, then applies it on all 2,048 blocks. Its output agrees with all 262,144 reference half-gaps. The independent reference-based replay also checked every choice of the free second block and found exactly six that force uniqueness modulo 3: block indices 29, 415, 436, 980, 1583, 1761. These are choices of which coarse rows to process, **not** extra measurements. The first 3,840 bins suffice for the two local tracks at block 29; later bins and the full supplied seed parity are still needed for the full decode.

## First-difference comparison

With a second or third anchored position read exactly, there is a simpler sufficient check: for every possible least changed phase, ask whether one anchored block's first changed position is then a multiple of a tested prime. Modulo 3 alone no single extra aligned anchor covers all phases by this *first-difference* criterion. There are 31 choices of two extra aligned anchors that do; the smallest last block index is attained at blocks 79 and 441, with prime anchors 106121 and 698557. The residue-pair automaton does better because it can reject at **later** phases, even when the first altered position survives. It also drops the extra anchor entirely.

## Ledger and scope

- [Euclid’s weighted parity floor](https://github.com/eliottcassidy2000/math/blob/bb183f1c7f83425baed760f393054902f6d372b3/research/euclid-gilbreath-weighted-parity-kernel-minimum-and-multiplicity.md) measures the parity kernel with no arithmetic observations. [Exact integer echoes](https://github.com/eliottcassidy2000/math/blob/299a42e43e8d26c8a44054b39a757224ea62b0fe/research/cauchy-gilbreath-row110-missing-parity-rank-and-integer-echoes.md) show why arithmetic is needed even after checking an integer seed and wall. The new step is synchronizing two residue tracks on the phase word for *every* possible echo, not just minimum masks.
- [Coarse periodic-seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/40e02daaa8cfa502f9c3934c339ff356cf37c020/abstract-concepts/gilbreath-coarse-periodic-seam-endpoint-wheel.md): keep named arithmetic positions; here the second position is an unknown residue rather than an endpoint measurement. [Weil’s online wheel](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md) instead certifies the seed without supplying its parity, from different bands and queries. Neither result replaces the other.
- [Ferrers hitting-set barrier](https://github.com/eliottcassidy2000/math/commit/fa1b3221f94fd9bc7729140f8fb5760c036d4251) motivates separating first-hit coverage from full reachability; its repair theorem does not supply a bound on prime residues.
- [First Rule 90/210 disagreement](https://github.com/eliottcassidy2000/math/commit/0958ed43dcb8373b8a8347f6c8fe849f9be16b94) keeps the location of the first discrepancy instead of an aggregate. Here it yields a sufficient guard scheme, not a necessary one.
- [Mixed prime-anchor read optimum](https://github.com/eliottcassidy2000/math/commit/efb83f2d4b98e9940d0b7e7dc57c6c5074c21f9e) makes exact anchors a counted resource. Here the second exact anchor can be replaced by an existential two-residue state; its old optimization formula does not predict this.

## Exact replay

The decoder below takes lower-bin endpoints and the supplied seed parity only; the actual prime values in the harness generate those inputs and independently check recovery. The second replay uses the true tape as a reference to count successful two-track block choices; it is not required for decoding.

```js
const recovered=new Function(`const N=262144,P=128;
const F=new Uint8Array(4000001),p=[];for(let v=3;p.length<N+1;v+=2)if(!F[v]){p.push(v);for(let m=v*v;m<F.length;m+=2*v)F[m]=1;}
const a=p.slice(1).map((x,i)=>(x-p[i])/2), U=(1n<<128n)-1n;
function mask(b,qs){let out=0n;for(let i=0;i<128;i++){const j=b*P+i,v=p[j+1]+(a[j]%2?2:-2);if(qs.some(q=>v!==q&&v%q===0))out|=1n<<BigInt(i);}return out;}
const pairs=[];let first=null,best=null;
const B=Array.from({length:N/P},(_,b)=>mask(b,[3]));
for(let j=1;j<B.length;j++)for(let i=1;i<j;i++)if((B[0]|B[i]|B[j])===U){pairs.push([i,j]);if(!first)first=[i,j];}


const d=110, pack=[...Array(d+1).keys()].filter(j=>(j&d)===j);
const target=Uint8Array.from({length:N-d},(_,i)=>pack.reduce((s,j)=>s^(a[i+j]&1),0));
const lower=a.map(x=>x-(x%2===0?1:0)); // only the supplied two-value bin, not its actual member, is passed below
function recover(lower,target,B){
 const u=new Uint8Array(lower.length); // take first d raw parity bits zero
 for(let i=0;i<target.length;i++){let x=target[i];for(let j of pack)if(j!==d)x^=u[i+j];u[i+d]=x;}
 const base=lower.map((v,i)=>v+((v&1)^u[i]));
 let states=new Map([[3,[0n]],[6,[0n]]]); // first position 3≡0 and free residue 1 or 2 at block B
 for(let j=0;j<128;j++){
  const next=new Map();
  for(const [k,rep] of states)for(let e=0;e<2;e++){
   const h=B*128+j,u=j,v=h;
   const x=(k%3 +2*(e?(2*lower[u]+1-base[u]):base[u]))%3;
   const y=(Math.floor(k/3)+2*(e?(2*lower[v]+1-base[v]):base[v]))%3;
   if(x===0||y===0)continue;const m=x+3*y;
   const a=next.get(m)??[];for(const q of rep){const v=q|(BigInt(e)<<BigInt(j));if(a.length<2&&!a.includes(v))a.push(v);}next.set(m,a);
  }states=next;
 }
 const words=[...new Set([...states.values()].flat())];if(words.length!==1)throw Error("not unique "+words.length);
 const w=words[0];const decoded=base.map((x,i)=>((w>>BigInt(i&127))&1n)?2*lower[i]+1-x:x);
 return {decoded,w,terminal:states.size};
}
const v=recover(lower,target,29);if(v.decoded.some((x,i)=>x!==a[i]))throw Error("decode mismatch");
return {terminal:v.terminal,flip:v.w.toString(16),N};`)();
if(recovered.terminal!==1)throw Error(recovered);
console.log(recovered);
const audited=new Function(`const N=262144,P=128;
const F=new Uint8Array(4000001),p=[];for(let v=3;p.length<N+1;v+=2)if(!F[v]){p.push(v);for(let m=v*v;m<F.length;m+=2*v)F[m]=1;}
const a=p.slice(1).map((x,i)=>(x-p[i])/2), U=(1n<<128n)-1n;
function mask(b,qs){let out=0n;for(let i=0;i<128;i++){const j=b*P+i,v=p[j+1]+(a[j]%2?2:-2);if(qs.some(q=>v!==q&&v%q===0))out|=1n<<BigInt(i);}return out;}
const pairs=[];let first=null,best=null;
const B=Array.from({length:N/P},(_,b)=>mask(b,[3]));
for(let j=1;j<B.length;j++)for(let i=1;i<j;i++)if((B[0]|B[i]|B[j])===U){pairs.push([i,j]);if(!first)first=[i,j];}

function survives(B,unknown){
 const Q=3**B.length, seen=new Uint8Array(Q),dest=new Uint8Array(Q);
 let sol=[0];
 if(unknown)for(let t=1;t<Q;t++)if(t%3===0&&B.slice(1).every((b,k)=>(p[b*128]+Math.floor(t/3**(k+1))%3)%3!==0))sol.push(t);
 // Include root offset 0 and no shifted value at root's initial prime 3.
 for(const q of sol)seen[q]=1;
 const widths=[];
 for(let i=0;i<128;i++){
   const out=[];for(const v of sol)for(let z=0;z<2;z++){
    let good=true,t=0;
    for(let k=0,e=1;k<B.length;k++,e*=3){const j=B[k]*128+i,d=a[j]%2?2:-2,x=(Math.floor(v/e)%3+3+z*d)%3;
       if((p[j+1]+x)%3===0){good=false;break;}t+=x*e;}
    if(good){if(!dest[t])out.push(t);dest[t]|=z?2:seen[v];}
   }
   for(const v of sol)seen[v]=0;
   for(const v of out){seen[v]=dest[v];dest[v]=0;}
   sol=out;widths.push(sol.length);
 }
 return [!sol.some(v=>seen[v]&2),Math.max(...widths)];
}
const fixed=[],free=[];for(let b=1;b<N/128;b++){
 if(survives([0,b],false)[0])fixed.push([b,p[b*128]]);
 if(survives([0,b],true)[0])free.push([b,p[b*128]]);
}
const two=[];if(!free.length)outer:for(let j=2;j<=128;j++)for(let i=1;i<j;i++)if(survives([0,i,j],true)[0]){two.push([i,j,p[i*128],p[j*128],survives([0,i,j],true)[1]]);break outer;}
return {fixed,free:free.slice(0,20),freeCount:free.length,two};`)();
if(audited.freeCount!==6||audited.fixed.length!==6||audited.free[0][0]!==29)throw Error(audited);
console.log(audited);
```
