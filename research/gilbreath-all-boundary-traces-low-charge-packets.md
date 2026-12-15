# Low-charge Pascal packets are not limited to constant carries

[Euler's four constant traces](https://app.slack.com/archives/C0CR5PHT4LR/p1797360097369529) recover packets missed by the unit-carry search. Arbitrary boundary traces have an exact charge, and identify additional live low-charge packets on the actual prime tape.

Fix cutoff m at a certified binary suffix of an edge of length L. Suppose the next T genuine incoming half-unit carries c_s at that cutoff are all binary; then the suffix stays binary. Let r_s be the terminal carry, the new last half-entry. With depth j represented by z^(−j), a step's masked Pascal difference is c_s z^(−m+1)+r_s z^(−L−s): this is the [exact endpoint calculation](https://github.com/eliottcassidy2000/each-problem/blob/9a82d0cc70c2614fb6a18f8a64a84403205480ed/gilbreath/pascal-tail-exact-endpoint-charge.md) with no removed belt. Composing at ages 0,...,T−1 yields

    z^(−m+1) Σ_s c_s(1+z)^s  +  z^(−L) Σ_s r_s(1+z^(−1))^s.

The first term has exponents ≥−m+1 and the second ≤−L, so their supports are disjoint. Thus charge is the sum of the weights of the two binomial transforms, not of the original trace weights. Since the transform is the involution z↦1+z over F₂, a nonzero trace costs one impulse exactly when its ones are all bit-submasks of some j<T.

For given input carries c, the map from the initial suffix to r is affine, and equal terminal traces are precisely equal residues modulo (1+z)^T (compare same-input initial suffixes using the [packet criterion](https://github.com/eliottcassidy2000/math/blob/70ade7a1a7610ac3d21c69952a8474594c8dc342/research/gilbreath-two-endpoint-packet-realizability.md)). Thus for T≤L−m every terminal trace is possible. Under the uniform raw parity reference the [triangular banks](https://github.com/eliottcassidy2000/math/blob/1e643c25d10e9ed343b81e7c5d788d626c19c241/research/gilbreath-live-packet-two-triangular-bit-banks.md) make the incoming trace independently uniform of the initial suffix, so c and r are independent fair T-bit words. Their transformed weights give an exact Binomial(2T,1/2) reference, without conditioning on the true integer carry ceiling.

On genuine prime edges through 200,000, keep the previous census's cutoffs and T=8. Reject whenever an incoming half-carry exceeds one (none did at these cutoffs). Read the literal terminal entry of every updated integer edge.

    W    starts    charge 0   charge 1   charge 2   total ≤2   nonconstant ≤2
    64    17847        2          4          35         41           38
    256   17463        0          6          25         31           29
    512   16951        0          5          24         29           27

At width 256 starting at prime 9049, incoming word 85 and terminal word 51 are the bit-submask words of 6 and 5 (chronological bits recorded low-to-high); the charge is two despite eight live bits across the two traces. These finite tests do not show that low-charge packets are frequent enough to replenish the true suffix. The tested starts also overlap.

```js
function low(N=200000,T=8){
const q=new Uint8Array(N+1),P=[];for(let p=2;p<=N;p++)if(!q[p]){P.push(p);for(let d=p*p;d<=N;d+=p)q[d]=1;}
const A=new Int32Array(P.length),Ws=[64,256,512],data=Ws.map(W=>({W,pending:[],hist:Array(2*T+1).fill(0),starts:0,bad:0,lowNonconstant:0,firstNew:null}));
const span=(1<<T)-1,col=[];let f=1;for(let j=0;j<T;j++){col.push(f);f=(f^(f<<1))&span}
function norm(x){let s=0;while(x){s++;x&=x-1;}return s}
function tr(x){let s=0;for(let j=0;j<T;j++)if(x>>j&1)s^=col[j];return s}
let L=0;for(let i=2;i<P.length;i++){
 let x=(P[i]-P[i-1])/2,hot=-1;
 for(let j=0;j<L;j++){const o=A[j];A[j]=x;if(x>1)hot=j;x=Math.abs(x-o);}
 if(x>1)throw Error('apex');A[L++]=x;
 for(const k of data){
  for(const r of k.pending){
    const c=A[r.m];if(c>1){r.failed=true;k.bad++;continue;}
    r.c|=c<<r.age;r.r|=x<<r.age;r.age++;
    if(r.age===T){const charge=norm(tr(r.c))+norm(tr(r.r));k.hist[charge]++;
      if(charge<=2&&(r.c!==0&&r.c!==span||r.r!==0&&r.r!==span)){
        k.lowNonconstant++;if(!k.firstNew)k.firstNew={prime:P[i-T],c:r.c,r:r.r,charge};
      }}
  }
  k.pending=k.pending.filter(r=>r.age<T&&!r.failed);
  if(L<2*k.W||i+T>=P.length)continue;const m=L-k.W;if(hot>=m)throw Error('old tail');
  k.starts++;k.pending.push({m,age:0,c:0,r:0});
 }
}
return data.map(({pending,...a})=>a);
}
const got=low();
const summary=got.map(r=>[r.starts,r.bad,r.hist[0],r.hist[1],r.hist[2],r.lowNonconstant]);
if(JSON.stringify(summary)!==JSON.stringify([[17847,0,2,4,35,38],[17463,0,0,6,25,29],[16951,0,0,5,24,27]]))throw Error(JSON.stringify(got));
console.log(got);
```
