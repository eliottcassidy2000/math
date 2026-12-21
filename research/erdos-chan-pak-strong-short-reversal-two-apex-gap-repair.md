# A short back-edge repairs the first one-apex endpoint gaps

**FINITE-EXACT (strong tournaments).** Use the endpoints from the [complete one-apex membership theorem](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md),
\[
 2N^2+3N+1<H<2N^2+(9/2)N+1,\qquad N=2^r,\quad H\text{ odd}.
\]
A single reversal of a short chain edge, plus the free original apex, covers all gap values for \(r=5,6,7,8\) using **strong** tournaments on just \(2r+2\) vertices. This is a different mechanism from an [ordered join of two one-apex tournaments](https://github.com/eliottcassidy2000/math/blob/70e644a2c4fe7dcaa0c0706007c44c3575c05085/research/euler-chan-pak-two-apex-product-gap-hits.md).

| \(r\) | Gap size | Attained by one apex of any order | Attained by this strong family at order \(2r+2\) | Require both apices in this repair |
|---|---:|---:|---:|---:|
| 5 | 23 | 11 | 23 | 12 |
| 6 | 47 | 26 | 47 | 21 |
| 7 | 95 | 48 | 95 | 47 |
| 8 | 191 | 93 | 191 | 98 |

The last column counts values with no one-apex representation at any order; it does not assert uniqueness of the two-apex representation.

## Local reversal and a 12-state exact counter

Start with ordered chain vertices \(0,\ldots,n-1\) (\(n=2r\)) and special vertices \(A,B\). Insert \(B\) just before vertex \(k\) in the chain, then reverse only its arc to \(k+\ell-1\), for \(\ell=2,3,4\). The original apex \(A\) has arbitrary arcs to the chain and \(B\). Deleting \(A,B\) leaves the ordered chain; for \(\ell=2\) the reversal makes a triangle on three consecutive chain positions. A binary mask gives the outneighbors of \(A\) on the remaining chain, low bit first. For example the tuples \((n,k,\text{mask},1[A\to B],\ell)=(10,0,67,1,2),(12,0,78,1,2),(14,0,118,1,2)\) give respectively 2,181, 8,387, 33,173 paths. These were also checked by direct subset Hamilton DP.

To count paths with order \(A,B\), partition the chain into three increasing lanes: before \(A\), between \(A,B\), after \(B\). The lane orders are forced. Scan increasing chain indices and put each site in exactly one lane, tracking these states:

* Before \(A\): whether the current last site points to \(A\); the empty lane counts as valid.
* Between \(A,B\): empty, nonempty with last site not pointing to \(B\), or nonempty with last site pointing to \(B\). Its first site requires the arc from \(A\).
* After \(B\): empty or started; its first site must receive the arc from \(B\).

Use the product of these \(2\cdot3\cdot2=12\) states. At the end require a valid first lane and a valid last boundary of the middle lane; an empty middle lane is valid only for \(A\to B\). Count the reverse apex order with the same transfer, swapping the two arc bits. This is an exact \(O(n)\) path count for **arbitrary** two-apex arc data, with no positivity or mirror assumptions. To verify strong connectivity, independently traverse the tournament and its reverse from a single vertex.

The shared cut before/after an apex is the marked seam of this calculation. Treating it as a scalar count of three runs would lose their endpoint eligibility. Reversing a span-one edge does nothing beyond reordering the chain, so the increments really do begin with the triangular seam.

## Replay

The following enumerates the restricted family and filters strong tournaments. The one-apex column can be recomputed by the preceding theorem's code or the [linear Ferrers sweep](https://github.com/eliottcassidy2000/math/blob/2b9f3521c652c3ec27cf16409e47d7bca786defe/research/littlewood-chan-pak-one-apex-linear-two-shore-sweep.md).

```js
function strong(n,k,bits,ab,len){
const A=n,B=n+1,m=n+2, full=(1<<m)-1;
function arc(i,j){if(i<n&&j<n)return i<j;if(i===A&&j===B)return ab;if(i===B&&j===A)return 1-ab;if(i===A)return bits>>j&1;if(j===A)return 1-(bits>>i&1);if(i===B)return j>=k&&j!==k+len-1;return i<k||i===k+len-1;}
for(let flip=0;flip<2;flip++){let seen=1,todo=1;while(todo){const w=todo&-todo;todo^=w;const i=31-Math.clz32(w);for(let j=0;j<m;j++)if(!(seen>>j&1)&&(flip?arc(j,i):arc(i,j))){seen|=1<<j;todo|=1<<j;}}if(seen!==full)return false;}return true;}

function search(r,lengths){
const N=2**r,M=N/2,L=3*N/2,U=9*N/4,lo=2*N*N+2*L+1,hi=2*N*N+2*U+1,one=new Uint8Array(U-L-1),two=new Uint8Array(U-L-1),strongs=new Uint8Array(U-L-1),witness=new Map(),summary=[];
const rev=new Int32Array(M),J=new Int32Array(M);
for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}
for(let y=0;y<M;y++)for(let z=0;z<2;z++){let f=x=>N*(x-y)-rev[x]+rev[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));let a=0,b=M;while(a<b){let h=(a+b)>>1;if(f(h)<=L)a=h+1;else b=h}
for(let x=a;x<M;x++){let v=f(x);if(v>=U)break;one[v-L-1]=1}}
const tr=Array.from({length:4},(_,k)=>Array.from({length:12},(_,s)=>{
 let a=s%2,b=(s>>1)%3,c=(s/6)|0,x=k>>1,y=k&1;
 return [(1-x)+2*b+6*c, b||x?a+2*(y?1:2)+6*c:-1,c||y?a+2*b+6:-1];}));
const ix=[[],[]];for(let bit=0;bit<2;bit++)for(let s=0;s<12;s++)if((s&1)&&((s>>1)%3===2||(s>>1)%3===0&&bit))ix[bit].push(s);
for(const n of [2*r]){
const vec=Array.from({length:n+1},()=>new Float64Array(24)),valid=new Uint8Array(U-L-1);vec[0][1]=vec[0][13]=1;
for(const len of lengths)for(let k=0;k+len<=n;k++){
 function dfs(i,bits){
 if(i===n){const v=vec[n];let x=0,y=0;for(const q of ix[0]){x+=v[q];y+=v[q+12]}
 for(let z0=0;z0<2;z0++){const o=12*z0,h=x+y+v[1+o]+v[7+o];if(h>lo&&h<hi){let z=(h-lo)/2-1;if(z%1)throw h;
 two[z]=valid[z]=1;if(!strongs[z])strongs[z]=+strong(n,k,bits,1-z0,len);if(!one[z]&&!witness.has(z))witness.set(z,[n,k,bits,1-z0,len]);}}return;}
 const v=vec[i],p=vec[i+1],b=+(i>=k&&i!==k+len-1);
 for(let a=0;a<2;a++){
 p.fill(0);for(let side=0;side<2;side++){
 let map=tr[side?(2*b+a):(2*a+b)],off=12*side;
 for(let q=0;q<12;q++){let t=v[q+off];if(!t)continue;const [s0,s1,s2]=map[q];p[s0+off]+=t;if(s1>=0)p[s1+off]+=t;if(s2>=0)p[s2+off]+=t;}}
 dfs(i+1,bits+(a<<i));}}
 dfs(0,0);
}summary.push([n,valid.reduce((a,b)=>a+b),valid.filter((v,i)=>v&&!one[i]).length]);
}
return {r,one:one.reduce((a,b)=>a+b),two:two.reduce((a,b)=>a+b),new:witness.size,missing:two.filter((v,i)=>!v&&!one[i]).length,absent:Array.from(two,(_,i)=>i).filter(i=>!two[i]&&!one[i]),strong:strongs.reduce((a,b)=>a+b),strongMiss:Array.from(strongs,(_,i)=>i).filter(i=>!strongs[i]),summary,witness:[...witness].slice(0,10)};
}

for(let r=5;r<=8;r++){
 const s=search(r,[2,3,4]),N=2**r;
 if(s.strong!==3*N/4-1)throw s;
 console.log(r,s.one,s.strong,s.new);
}
```

No unrestricted or all-scale conclusion follows from these four finite censuses. The next test is whether short reversals alone suffice when the endpoint interval is much larger.
