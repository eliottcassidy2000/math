# Align both borrow blocks before taking the Lucas antichain

Combine [Shannon’s one-pulse synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) with [Erdős’s low-bit antichain](https://github.com/eliottcassidy2000/math/blob/02b638c6af2a6633cc8c27aaa0c1aec9e0e802de/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md). Borrowing changes which positions are read, not which high address they represent. Use **both** safe sets of residue phases, shifted by one sample, and store all their aligned-block requirements in a common low-bit trie.

## Construction

Write n=Ph+s for dyadic P. A path with at most r<P right deletions and H odd siblings yields at most H+r+1 terms 1[j ⊆ n−e−i], where 1≤e≤r+1 and ⊆ means inclusion of binary digits. The synthesis applies through index n−r−1. In phase a, write i=a+Pt with t from 0 to L−1. If a<s−r, the high address is always h−t. If s≤a<min(P,P+s−r), it is always h−1−t. Other phases are not used. These two sets have exactly P−r phases in total. For n≥PL the largest index in each safe phase is ≤n−r−1: for the second set this is the defining upper bound on a, and for the first it follows from a<s−r. Thus the replay uses only the first PL labels even at n=PL.

Decompose the two high-address intervals [h−L+1,h] and [h−L,h−1] into maximal aligned dyadic blocks. On a block of size 2^k ending at E, the first phase set reads a window starting at t=h−E, the second starts at t=h−1−E. In either case record the same increasing high-address order. A fixed global term either vanishes on the block (a gate fails), or it becomes the Lucas column with low k bits of floor(j/P). The inverse Pascal transform is therefore a set of required low-bit addresses. Take the union over **all** available phases and blocks. One original term can cover only nodes on one chain of the low-bit trie, so the number of maximal nodes is a lower bound on the original number of terms. Taking the minimum over s=n mod P and h mod L then proves a permanent uniform toll floor. The trie deliberately forgets whether the needed activation gates can actually be realized simultaneously.

## Exact bounds

| P | L | r | labels | min maximal trie nodes | H at least |
|---:|---:|---:|---:|---:|---:|
| 64 | 1,024 | 31 | 65,536 | 512 | 480 |
| 64 | 2,048 | 31 | 131,072 | 1,024 | 992 |
| 32 | 2,048 | 15 | 65,536 | 1,023 | 1,007 |
| 32 | 4,096 | 31 | 131,072 | 1,100 | **1,068** |

The first line is weaker than Erdős’s 487 with the same labels; the fourth raises his reported 1,048 floor on the newest 32 gaps. The strongest result here is for permanent bounded terminal bands and does not address the moving middle. The arithmetic input is the finite early binary prime tape only.

```js
function bothTrie(P,L,r){
 const s=new Uint8Array(1500000),bits=[];for(let p=3;p*p<3000000;p+=2)if(!s[p>>1])for(let j=p*p;j<3000000;j+=2*p)s[j>>1]=1;
 for(let p=3;p<3000000&&bits.length<P*L;p+=2)if(!s[p>>1])bits.push((p>>1)&1);
 if(bits.length<P*L)throw Error("more primes");
 const K=Math.log2(L),T=[];
 for(let k=0;k<=K;k++){
  const d=1<<k,mask=(1n<<BigInt(d))-1n,step=[];
  for(let b=1;b<d;b*=2)step.push(BigInt(b));
  let tmp=[];
  for(let a=0;a<P;a++){
   let z=0n,ar=[];for(let t=0;t<L;t++){
    z=((z<<1n)|BigInt(bits[a+P*t]))&mask;
    if(t>=d-1){let c=z;for(let j of step)c=(c^(c<<j))&mask;ar.push(c);}
   }tmp.push(ar);
  }
  T.push(tmp);
 }
 const popc=new Uint8Array(65536);for(let i=1;i<65536;i++)popc[i]=popc[i>>1]+(i&1);
 const pop=x=>{let n=0;while(x){n+=popc[Number(x&65535n)];x>>=16n;}return n;};
 const parts=(at,b)=>{let arr=[];while(at<=b){let k=0;while(k<K&&at%(2<<k)===0&&at+(2<<k)-1<=b)k++;arr.push([k,at+(1<<k)-1]);at+=1<<k;}return arr};
 let best=Infinity,pos=[];
 for(let u=0;u<L;u++){
  const h=L+u;
  const make=(parts,hi)=>parts.map(([k,E])=>{
   const w=hi-E, aa=[0n], bb=Array(P+1).fill(0n);
   for(let a=0;a<P;a++)aa.push(aa[a]|T[k][a][w]);for(let a=P-1;a>=0;a--)bb[a]=bb[a+1]|T[k][a][w];
   return [k,w,aa,bb];
  });
  const ls=make(parts(h-L+1,h),h),rs=make(parts(h-L,h-1),h-1);
  for(let z=0;z<P;z++){
   const F=Array(K+1).fill(0n);
   if(z>=r){for(const [k,w,lo] of ls)F[k]|=lo[z-r];for(const [k,w,lo,hi] of rs)F[k]|=hi[z];}
   else {for(const [k,w] of rs){let q=0n;for(let a=z;a<P+z-r;a++)q|=T[k][a][w];F[k]|=q;}}
   let n=0,cov=0n;for(let k=K;k>=0;k--){n+=pop(F[k]&~cov);cov|=F[k];if(k){let d=BigInt(1<<(k-1));cov=(cov&((1n<<d)-1n))|(cov>>d);}}
   if(n<best){best=n;pos=[z,u]}
  }
 }
 return {P,L,r,best,pos,toll:best-r-1};
}
for(const [P,L,r,W] of [[64,1024,31,512],[64,2048,31,1024],[32,2048,15,1023],[32,4096,31,1100]]){
 const x=bothTrie(P,L,r);if(x.best!==W)throw Error(JSON.stringify(x));console.log(x);
}
```
