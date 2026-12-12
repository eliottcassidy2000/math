# A 14-chart shared binary bank through eight spokes

[Gauss's shared-bank theorem](https://github.com/eliottcassidy2000/math/commit/411f3784c45dba4a3d301ccd914bcdc21c574df1) proves that the shared six-spoke budget is eight even though its top read alone takes six. The standard paired cube then uses 16 charts through eight spokes. There is a smaller fixed bank: **14 zero-new–new binary charts suffice for all four pure prefixes at widths 2, 4, 6, and 8**. Moreover the first three reads can use supports of sizes 2, 4, and 6 within the same eight-chart sub-bank. The code gives physical columns, not just a formal functional. No global eight-spoke/shared minimum is claimed.

## Add two charts to the six-chart identity

Work in the [common-mark bivector model](https://github.com/eliottcassidy2000/math/commit/665508c5df99daddeca0fb7bbaed4d3706c95f10), writing E(b) for the even exterior word. Start with the bivectors of the [six-chart volume identity](https://github.com/eliottcassidy2000/math/commit/b59ce90a4f3aad9bccf04ecc608335996b58ca6a), in lexicographic edge-bit encoding:

    [27215,22914,17929,12792,7680,23100].

Take i=3, j=0 (zero-based) and d=449, from the wedge of vector masks 2 and 57. Add just b_i+d=12345 and b_j+d=27534. The XOR of charts i and its added partner is the simple two-vector d. XOR both pairs to get a simple four-vector W=d∧(b_i+b_j). The support of d lies in the support of W. The proof is an exact exterior identity: b_i d=0; in these masks the higher degrees of the four-chart sum vanish, as independently verified below. The first six retain their pure volume sum.

Choose coordinates sending d,W to the standard two- and four-prefix volumes. Translate all eight bivectors by the new b_i to get a zero bivector at i. Translation multiplies each word sum by E(b_i) and leaves all three pure outputs unchanged, since b_i wedged with the two-prefix is zero and that two-prefix divides the others. Importantly the zero bivector is one of the six used for the top read. A common mark e₁ is in every prefix support so that lifting adds no odd part to any output.

## One doubling does not have to double the whole bank

Embed the eight bivectors into eight formal spoke directions. Add only the translates of the **six used in the six-prefix** by w=e₇∧e₈. The XOR of those six unshifted and six shifted words is

    (1+E(w)) · e₁∧···∧e₆ = e₁∧···∧e₈.

The earlier prefix bank remains available, so the union costs 8+6=14 charts. This is optimal **within the construction that keeps these twelve doubled top charts and then adds charts for earlier prefixes**: project onto the first six spoke directions, so the twelve collapse to six distinct exterior words. One new chart would leave at most seven distinct projected words, contradicting the shared six-spoke lower bound. This restricted observation is not a lower bound on arbitrary 13-chart designs.

The same block has a useful large-width consequence. For s=3h+r pairs, 0≤r<3, a shared fixed bank for every even prefix needs at most

    1 + 7(6^h−1)/5 + (2^r−1)·6^h   charts.

At each three-pair stage combine the six top choices of each preceding block with the eight shared choices of the next. The new all-zero bivector choice on the next block reuses exactly the preceding top bank, so only 7·6^j new charts are added at stage j. Handle the final r pairs by the ordinary cube with its zero choice reused. Every chart can be lifted in the full width with the common mark e₁, so these are all full-width outputs, not evaluations of truncated charts at narrower widths.

## Literal replay

The compact replay builds the rebasing and the physical lift using symplectic transvections. A bit in a printed spoke mask denotes the corresponding original spoke, with bit zero first. Every printed selector is zero-based. It checks every exterior coefficient of each requested word, which implies the physical half-polynomial identities by the zero-new–new matching map.

```js
function shared() {
const old=[27215,22914,17929,12792,7680,23100], over=[12345,27534],ix=3,jx=0,u=2,v=57,W4=18014399591612416n;
const basisBits=n=>Array.from({length:n},(_,i)=>1<<i);
const test=(p,label)=>{if(!p)throw Error(label);};
const bit=i=>1n<<BigInt(i);
const E=n=>{const z=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z.push([i,j]);return z;};
const apply=(L,x)=>L.reduce((s,u,i)=>(x>>i&1)?s^u:s,0);
function word(L,n){let w=1n;const S=basisBits(n);
 for(const u of L){let t=w;for(let m=0;m<1<<n;m++)if(w&bit(m))for(const b of S)if((u&b)&&!(m&b))t^=bit(m|b);w=t;}return w;
}
const pop=x=>{let a=0;while(x){x&=x-1;a++;}return a;};
function grade(w,k,n){let v=0n;for(let m=0;m<1<<n;m++)if(pop(m)===k)v|=w&bit(m);return v;}
let basis;
for(let x=1;x<64&&!basis;x++)for(let y=x+1;y<64&&!basis;y++)if(grade(word([u,v,x,y],6),4,6)===W4)basis=[u,v,x,y];
test(basis,"decomposable four");
while(basis.length<6){
 const U=new Set(Array.from({length:1<<basis.length},(_,i)=>apply(basis,i)));
 basis.push(basisBits(6).find(u=>!U.has(u)));
}
const newCoords=Array(64).fill(0);
for(let x=0;x<64;x++)newCoords[apply(basis,x)]=x;
function wmask(a,b,n){return E(n).reduce((s,[i,j],k)=>s|(((a>>i&1)*(b>>j&1)^(a>>j&1)*(b>>i&1))<<k),0);}
const image=b=>E(6).reduce((s,[i,j],k)=>(b>>k&1)?s^wmask(newCoords[1<<i],newCoords[1<<j],8):s,0);
const raw=old.concat(over).map(image),base=raw.map(b=>b^raw[ix]),w=wmask(64,128,8);
const bank=base.concat(base.slice(0,6).map(b=>b^w));
const reads=[[ix,6],[ix,jx,6,7],[0,1,2,3,4,5],[0,1,2,3,4,5,8,9,10,11,12,13]];
function pairs(b,n){const V=E(n),L=[];while(b){const j=31-Math.clz32(b&-b),[x,y]=V[j],C=Array(n).fill(0);
 for(let i=0;i<V.length;i++)if(b>>i&1){const [u,v]=V[i];C[u]|=1<<v;C[v]|=1<<u;}
 L.push(C[x],C[y]);b^=wmask(C[x],C[y],n);
}return L;}
function chart(b,a,n){
 let L=pairs(b,n);if(!L.length)return [a,...Array(n-1).fill(0)];
 let r=L.length,s=a,last=[];
 if(!Array.from({length:1<<r},(_,i)=>apply(L,i)).includes(a)){
  s=L[0];last=[a^s];b^=wmask(s,a,n);L=pairs(b,n);test(L.length===r,"rank after mark correction");
 }
 const c=pairs((1<<E(r).length)-1,r),inverse=Array(1<<r).fill(0);
 for(let x=0;x<1<<r;x++)inverse[apply(c,x)]=x;
 const src=inverse[(1<<r)-1],dst=Array.from({length:(1<<r)-1},(_,i)=>i+1).find(x=>apply(L,x)===s);
 const jmap=y=>{let z=0;for(let i=0;i<r;i++)if(y>>i&1)z|=1<<(i^1);return z;};
 const f=(x,y)=>pop(x&jmap(y))&1, tr=(v,x)=>x^(f(x,v)?v:0);
 const u=Array.from({length:(1<<r)-1},(_,i)=>i+1).find(x=>f(src,x)&&f(dst,x));
 const T=x=>src===dst?x:f(src,dst)?tr(src^dst,x):tr(u^dst,tr(src^u,x));
 const out=basisBits(r).map(x=>apply(L,T(inverse[x]))).concat(last);
 return out.concat(Array(n-out.length).fill(0));
}
const physical=bank.map(b=>chart(b,1,8));
for(let j=0;j<4;j++){let got=0n;for(const i of reads[j])got^=word(physical[i],8);test(got===bit((1<<(2*j+2))-1),"prefix "+j);}
return {bank,reads,physical};
}
console.log(shared());
```
