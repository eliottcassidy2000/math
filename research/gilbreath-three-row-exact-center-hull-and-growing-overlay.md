# Exact three-row parity hulls: eliminate the outside variables first

[Euler's one-variable breakpoint theorem](https://github.com/eliottcassidy2000/math/blob/946e3cdce03c627e097bb16a08e73b63e2485eef/research/euler-gilbreath-three-row-diamond-arrangement.md) notes that box corners do not suffice after three rows. There is an exact rule for **four independent parity intervals**: eliminate the two exterior inputs before treating the middle pair. This also gives a finite width-independent answer by a two-dimensional integer arrangement.

## Outside elimination

For fixed middle values b,c, write u=|a-b|, v=|b-c| and w=|d-c|. The possible u and w are independent, contiguous step-two intervals. Their extrema are the nearest and farthest allowed distances to b and c. Reflect both sets about the single center v: the possible f=|u-v| and g=|w-v| are again independent step-two intervals. The depth-three output is |f-g|. Its exact hull uses the distance from zero to the interval F-G and the larger of max(F)-min(G), max(G)-min(F). This eliminates a and d at no cost depending on their widths. Enumerating just the middle pair therefore gives an exact parity hull; the code applies it only when that pair has at most 48 choices, then intersects it with the one- and two-stride bounds.

## Width-independent exact rule (an arrangement theorem)

On the stride-two parameter grid of b,c, all the formulas just used are min and max of finitely many affine forms with bounded integer slopes. For example the nearest distance from b to a stride-two interval [l,h] is max(l-b,b-h,epsilon), where epsilon is the fixed opposite-parity indicator; there is no variable rounding. This remains true for distance to F-G, since each range's parity is determined by the input parities. Thus both lower and upper outputs are piecewise affine in just two integer coordinates. Enumerate all pairwise comparison lines from evaluating these formulas symbolically (with their possible affine branches), and include the sides of the middle box.

General lattice fact: let a finite arrangement with integral normals of infinity norm at most K>=1 and rational intercepts subdivide a bounded box. A piecewise affine function continuous across those lines attains each integer extremum within infinity-distance 4K^3 of the intersection of **two independent boundary lines** from the arrangement, not necessarily a feasible corner. To prove this, choose a maximizing lattice point, breaking ties by lexicographic maximum, and a closed arrangement cell containing it. If the inequalities with slack <2K^2 had rank at most one, then a nonzero integer tangent step of infinity norm <=K exists: take a coordinate unit if none, or a perpendicular to a near normal. Both signs preserve every near inequality and cannot violate a farther one because the normal dot product has absolute value <=2K^2. One sign improves the affine objective or the lexicographic tie, contradiction. Hence two independent lines are near; Cramer's rule with determinant at least one places their intersection within 4K^3 coordinate distance. For minima reverse the objective. This supplies a width-independent exact enumeration for four arbitrary boxes, with a larger constant than the simple middle-pair loop. It also explains why the rule must consider internal breakpoints.

## Three strides of the growing staircase

At a new right-edge cell A_(t,i+1), the depth-three ancestors at i-2 are from endpoints t,t-1,t-2,t-3. Keep the extra comparison edge until that hull is read; at the first two new appends do not use three strides. Binary entries stay singleton with no need for the extra rule. The three-stride calculation computes the exact outer hull **conditional on its four ancestor boxes**, not every actual joint assignment to those ancestors.

At the actual anchor 9,973, fixing only the subsequent gap parities gives these horizons for arbitrary magnitudes up to the cap:

| Half-gap cap | Two strides | Three strides, center budget 48 | Last prime certified |
|---:|---:|---:|---:|
| 64 | 2,043 | **2,110** | 30,977 |
| 96 | 1,630 | **1,733** | 27,011 |
| 128 | 1,354 | **1,363** | 23,227 |

The hull elimination matched direct enumeration on 65,536 parity boxes with endpoints 0 through 6. The test does not establish an infinite prime-parity renewal law.

Archive links: [the two-row shared-parent rule](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) motivates keeping the shared variables then projecting; [BSD’s all-prime two-corner problem](https://github.com/eliottcassidy2000/math/blob/5fe7da87a637e4985ee9a99c967d754dfe8fa051/research/bsd-log-weighted-all-prime-ferrers-two-corners.md) is a contrasting example where true corners suffice; [the named Gilbreath wheel paths](https://github.com/eliottcassidy2000/math/blob/ad68dc7d33f9b56085017cb6202b2575c5cdee41/research/gilbreath-live-band-first-wheel-threshold-synchronous-pascal.md) reduce a larger read to two named surviving coordinates.

```js
function primes(n){const S=new Uint8Array(n+1),P=[];for(let p=2;p<=n;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=n;j+=p)S[j]=1;}return P;}
function diagonal(N){
 const P=primes(N).slice(1),A=new Uint16Array(P.length-1);let H=0;
 for(let j=1;j<P.length;j++){let x=(P[j]-P[j-1])/2;
  for(let i=0;i<j-1;i++){const z=A[i];A[i]=x;x=Math.abs(x-z);}A[j-1]=x;
  if(x>1)throw Error('apex');
 }return [P.at(-1),A];
}



function exactThird(al,ah,bl,bh,cl,ch,dl,dh){
 let low=Infinity,high=-Infinity;
 for(let b=bl;b<=bh;b+=2)for(let c=cl;c<=ch;c+=2){
  const v=Math.abs(b-c),u0=gapAbs(al-b,ah-b),u1=Math.max(ah-b,b-al),
        w0=gapAbs(dl-c,dh-c),w1=Math.max(dh-c,c-dl);
  const f0=gapAbs(u0-v,u1-v),f1=Math.max(u1-v,v-u0),g0=gapAbs(w0-v,w1-v),g1=Math.max(w1-v,v-w0);
  low=Math.min(low,gapAbs(f0-g1,f1-g0));high=Math.max(high,f1-g0,g1-f0);
 }
 return [low,high];
}
function gapAbs(l,u,m=2){if(l>0)return l;if(u<0)return -u;const r=((l%m)+m)%m;return Math.min(r,m-r);}
function diamond(al,ah,bl,bh,cl,ch){
 const low=Math.min(gapAbs(al-ch,ah-cl),gapAbs(al+cl-2*bh,ah+ch-2*bl,al===ah&&cl===ch?4:2));
 function at(b){return Math.max(Math.max(ah-b,b-al)-gapAbs(cl-b,ch-b),Math.max(ch-b,b-cl)-gapAbs(al-b,ah-b));}
 return [low,Math.max(at(bl),at(bh))];
}
function tripleGrow(A,par,cap,limit=48){
 const N=A.length+par.length,K=(N+31)>>5;
 let lo=new Uint32Array(N),hi=new Uint32Array(N),olo=new Uint32Array(N),ohi=new Uint32Array(N),nl=new Uint32Array(N),nh=new Uint32Array(N);
 let W=new Uint32Array(K),O=new Uint32Array(K),Q=new Uint32Array(K),F=new Uint32Array(K),flo=new Uint32Array(N),fhi=new Uint32Array(N),farHot=-1;lo.set(A);hi.set(A);let hot=-1,oldHot=-1;
 const msk=k=>k===32?-1:(1<<k)-1;
 for(let i=0;i<A.length;i++){if(A[i]&1)W[i>>>5]|=1<<(i&31);if(A[i]>1)hot=i;}
 const pre=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;};
 let gains=0,visits=0,tries3=0,gains3=0;
 for(let t=0;t<par.length;t++){
  const L=A.length+t,want=par[t],H=typeof cap==="function"?cap(t):cap;let a=want?1:2,b=H-((H^want)&1);
  if(b<a||H>0xffffffff)throw Error("no legal feeds");
  let j=0,next=-1,u=0,v=0,uu=0,vv=0;
  for(;j<L&&(j<=hot||b>1);j++){
   const p=j>>>5,o=j&31,bit=(W[p]>>>o)&1,c=j<=hot?lo[j]:bit,d=j<=hot?hi[j]:bit,r=(a^c)&1;
   nl[j]=a;nh[j]=b;if(b>1)next=j;
   Q[p]=(Q[p]&~(1<<o))|((a&1)<<o);
   let m=Math.max(0,c-b,a-d),M=Math.max(b-c,d-a);
   a=m+((m^r)&1);b=M;
   if(t>0&&j>0){
    const k=j-1,e=(O[k>>>5]>>>(k&31))&1;
    const [l,h]=diamond(nl[k],nh[k],u,v,k<=oldHot?olo[k]:e,k<=oldHot?ohi[k]:e);
    if(l>a||h<b)gains++;a=Math.max(a,l);b=Math.min(b,h);if(a>b)throw Error("empty intersection");
   }
   if(t>1&&j>1&&b>1){
    const k=j-2,e=(O[k>>>5]>>>(k&31))&1,f=(F[k>>>5]>>>(k&31))&1;
    const A0=nl[k],A1=nh[k],B0=uu,B1=vv,C0=k<=oldHot?olo[k]:e,C1=k<=oldHot?ohi[k]:e,D0=k<=farHot?flo[k]:f,D1=k<=farHot?fhi[k]:f;
    if((1+(B1-B0)/2)*(1+(C1-C0)/2)<=limit){
     const [low,high]=exactThird(A0,A1,B0,B1,C0,C1,D0,D1);
     tries3++;if(low>a||high<b)gains3++;
     a=Math.max(a,low);b=Math.min(b,high);if(a>b)throw Error("empty triple");
    }
   }
   uu=u;vv=v;u=c;v=d;visits++;
  }
  if(j===L&&b>1)return {h:t,fail:b,visits,gains,tries3,gains3};
  for(;j<L;){
   const o=j&31,k=Math.min(32-o,L-j),p=j>>>5,mask=msk(k),
         x=(W[p]>>>o)&mask,y=pre(x),out=((y<<1)^(-a))&mask;
   Q[p]=(Q[p]&~(mask<<o))|(out<<o);a^=(y>>>(k-1))&1;b=a;j+=k;
  }
  Q[L>>>5]=(Q[L>>>5]&~(1<<(L&31)))|((a&1)<<(L&31));
  [F,O,W,Q]=[O,W,Q,F];[flo,olo,lo,nl]=[olo,lo,nl,flo];[fhi,ohi,hi,nh]=[ohi,hi,nh,fhi];
  farHot=oldHot;oldHot=hot;hot=next;
 }
 return {h:par.length,visits,gains,tries3,gains3};
}
const [q,A]=diagonal(10000),P=primes(50000),i=P.indexOf(q);
const G=P.slice(i+1,i+4001).map((p,j)=>((p-P[i+j])/2)&1);
for(const [H,want,last] of [[64,2110,30977],[96,1733,27011],[128,1363,23227]]){
 const r=tripleGrow(A,G,H,48);
 if(q!==9973||r.h!==want||P[i+r.h]!==last)throw Error("triple receipt");
}
```
