# Internal Mondrian lifts stabilize, and all higher bits are linear

For the published 24-piece named diagrams, preserve four odd widths and six odd half-heights, and impose normalized area \(4435200=2^8\cdot17325\) modulo \(2^K\) on each tile. At \(K\ge11\) the published valuation profile is the only one, either with [fixed terminals](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md) or [free terminals](https://github.com/eliottcassidy2000/math/blob/b2525b06ecd7ef19648984f3668d4447fe7b767a/research/mondrian-24-free-terminal-complete-eleventh-bit-census.md).

| K | Internal assignments at the published terminal pair | All assignments with both terminal differences free |
|---:|---:|---:|
| 11 | \(2^{83}\) | \(2^{93}\) |
| 12 | \(2^{84}\) | \(2^{95}\) |
| ≥13 | \(2^{85}\) | \(2^{K+84}\) |

For the last column use [Weil's transitive terminal moves](https://github.com/eliottcassidy2000/math/blob/1cd12669b4d93f61f6da66ff05abbd0e0d590cc9/research/mondrian-24-free-terminal-all-depth-image-and-uniform-fibers.md), which give exactly \(2^{K-1}\) terminal pairs and equal fibers. This counts signed modular assignments, not positive tilings.

## Integer parameterization and the Smith check

Use the [valuation-weighted tree basis](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md) separately on the two axis graphs. With the two terminals identified for increments, take a maximum spanning tree where the tile weights are their known side valuations. Each tree increment of level \(k\) is divisible by \(2^k\) and controls one interior coordinate. All non-tree constraints follow from the maximum spanning tree paths. To keep the side valuations exact around the published point, the allowable increments have the extra factor two. In the normalized side units the edges are therefore \(x_i+2(A t)_i\) and \(y_i+2(B t)_i\), for 23 integer parameters \(t\); here \(A,B\) also denote the matrices padded across the other axis. Divide the normalized unit area residual by two:
\[
G_i(t)= y_i(A t)_i+x_i(B t)_i+2(A t)_i(B t)_i .
\]
Delete the last row: the sum of all tile areas is the boundary product, so the row is determined by the others. The linear part \(J\) of these 23 rows has Smith exponents
\[
0^{15},\quad 1^5,\quad 2^2,\quad 4.
\]
These are valuations at 2, not the complete integral Smith factors. The sum is 13 and the maximum is four. Replay uses unit elimination modulo \(2^{32}\), always taking a pivot of smallest valuation.

## Why the plateau continues, not just a finite fit

Let \(m=K-9\), the precision for \(G\). Lifting in the 23 tree parameters from their residue mod 2 through mod \(2^8\) gives normalized counts (at m=1,…,8)
\[
 2^8,;2^{11},;2^{12},;2^{13},;2^{13},;2^{13},;2^{13},;2^{13}.
\]
At m=8, every passing vector satisfies \(t=0\bmod16\): this can be checked on the changes of normalized tree-edge units, all divisible by 32. Hence any higher solution stays in that disk. There, for \(t\ne0\) with minimum valuation \(s\ge4\), the quadratic part has valuation ≥\(1+2s\), strictly greater than the valuation of \(Jt\), which is at most \(s+4\) by Smith. Thus
\[
G(t)=0\bmod 2^m\quad\Longleftrightarrow\quad Jt=0\bmod 2^m
\qquad(m\ge8).
\]
The reverse direction starts in the same disk because the linear Smith kernel already forces \(t=0\bmod 2^{m-4}\). The normalized count is therefore exactly \(2^{13}\) at every higher precision, and the published layout is the only exact 2-adic point at its fixed terminals. The other finite lifts are not new exact points.

A raw coordinate chart mod \(2^K\) allows each tree parameter modulo \(2^{K-k-1}\), whereas the unit-area test only uses it mod \(2^m\). This adds \(8-k\) unconstrained high bits per edge, 31 on the width tree and 41 on the height tree. Add those 72 bits to the normalized counts above.

## Replay

```js
function run(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}


const variants=[V,H].map(G=>{const a=vertices(G);return [G.map(e=>e.map(t=>a.indexOf(t))),a.length]});
function maxTree(E,n,levels){
 let parents=Array.from({length:n},(_,i)=>i);const root=x=>parents[x]===x?x:(parents[x]=root(parents[x]));
 function join(a,b){a=root(a);b=root(b);if(a===b)return false;parents[a]=b;return true;}
 join(0,n-1);
 const T=[[0,n-1,99,-1]];
 for(const e of levels.map((_,j)=>j).sort((i,j)=>levels[j]-levels[i]))
  if(join(...E[e]))T.push([...E[e],levels[e],T.length-1]);
 if(T.length!==n-1)throw Error('tree');
 let M=[];
 for(const [u,v,k,i] of T){if(i<0)continue;
  let C=new Set([v]),L=[v];
  for(let j=0;j<L.length;j++)for(const [a,b,h,t] of T)if(t!==i){
   const y=(a===L[j]?b:b===L[j]?a:-1);if(y>=0&&!C.has(y)){C.add(y);L.push(y);}
  }
  M.push(E.map(([a,b],e)=>((+C.has(b)-+C.has(a))*2**k/2**levels[e]) ));
 }
 return M;
}

const V0=variants[0][0],H0=variants[1][0];
function go(v){
 const base={X:vertices(V),Y:vertices(H).map(x=>x/2)};const X0=V0.map(([a,b],i)=>(base.X[b]-base.X[a])/2**v[i]),Y0=H0.map(([a,b],i)=>(base.Y[b]-base.Y[a])/2**(8-v[i]));
 const AX=maxTree(...variants[0],v),AY=maxTree(...variants[1],v.map(k=>8-k)),cols=[...AX.map(a=>[a,Array(24).fill(0)]),...AY.map(a=>[Array(24).fill(0),a])];
 function syn(x,y){let a=0;for(let i=0;i<24;i++)a|=((x[i]+y[i])&1)<<i;return a;}
 let bs=new Map(),ker=[];
 function step(s,x){
   while(s){const p=s&-s;if(bs.has(p)){const [v,w]=bs.get(p);s^=v;x^=w;}else return [s,x];}
   return [s,x];
 }
 for(let j=0;j<cols.length;j++){const [s,x]=step(syn(...cols[j]),1<<j);if(s)bs.set(s&-s,[s,x]);else ker.push(x);}
 let K=[0];for(let x of ker)K=K.concat(K.map(y=>y^x));
 const pre=K.map(z=>{let a=Array(24).fill(0),b=Array(24).fill(0);for(let j=0;j<cols.length;j++)if(z>>j&1)for(let i=0;i<24;i++){a[i]+=cols[j][0][i];b[i]+=cols[j][1][i];}return [a,b];});
 let states=[[X0,Y0]], counts=[], compatible=[];
 for(let k=0;k<8;k++){let ns=[],passed=0;const q=2**k;for(const [x,y] of states){
   let s=0;for(let i=0;i<24;i++){const d=x[i]*y[i]-17325;if(d%(2*q)!==0)throw Error('prior');s|=((d/(2*q))&1)<<i;}
   const [r,x0]=step(s,0);if(r)continue;passed++;
   if(ns.length>320000)return {counts,compatible,tooMany:true,base};
   for(let z of K){let m=z^x0;let xx=x.slice(), yy=y.slice();for(let j=0;j<cols.length;j++)if(m>>j&1)for(let i=0;i<24;i++){xx[i]+=2*q*cols[j][0][i];yy[i]+=2*q*cols[j][1][i];}
     ns.push([xx,yy]);}
 }states=ns; counts.push(ns.length);compatible.push(passed);if(!states.length)break;}
 if(states.some(([x,y])=>x.some((a,j)=>(a-X0[j])%32!==0)||y.some((b,j)=>(b-Y0[j])%32!==0)))throw Error('branch missed actual disk');return {counts,compatible,base};
}
const v=[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8];
const X0=V.map(([a,b],i)=>(b-a)/2**v[i]),Y0=H.map(([a,b],i)=>(b-a)/2/2**(8-v[i]));
const AX=maxTree(...variants[0],v), AY=maxTree(...variants[1],v.map(k=>8-k));
const M=Array.from({length:23},(_,i)=>[...AX.map(x=>x[i]*Y0[i]),...AY.map(y=>y[i]*X0[i])].map(BigInt));
const md=1n<<32n, red=x=>(x%md+md)%md;
function val(n){n=red(n);let j=0;if(!n)return 32;while(!(n&1n)){n>>=1n;j++;}return j;}
function inverse(a){let y=1n;for(let k=0;k<6;k++)y=red(y*(2n-a*y));return y;}
const S=[];
for(let i=0;i<M.length;i++){
 let x=i,y=i,q=32;
 for(let j=i;j<M.length;j++)for(let k=i;k<M.length;k++){const z=val(M[j][k]);if(z<q){x=j;y=k;q=z;}}
 if(q===32)throw Error('singular');
 S.push(q);
 [M[i],M[x]]=[M[x],M[i]];for(let j=0;j<M.length;j++)[M[j][i],M[j][y]]=[M[j][y],M[j][i]];
 const d=1n<<BigInt(q), inv=inverse(red(M[i][i])/d);
 for(let j=i+1;j<M.length;j++){const c=red((red(M[j][i])/d)*inv);for(let k=i;k<M.length;k++)M[j][k]=red(M[j][k]-c*M[i][k]);}
}
function weightSum(E,n,levels){
 let P=Array.from({length:n},(_,i)=>i),tot=0;
 const rt=x=>P[x]===x?x:(P[x]=rt(P[x]));
 P[n-1]=0;
 for(const e of levels.map((_,i)=>i).sort((i,j)=>levels[j]-levels[i])){
   const a=rt(E[e][0]),b=rt(E[e][1]);if(a===b)continue;P[a]=b;tot+=8-levels[e];
 }
 return tot;
}
return [S,weightSum(...variants[0],v),weightSum(...variants[1],v.map(k=>8-k)),go(v)];

}
const [S,a,b,L]=run();
if(S.join()!=='0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,2,2,4'||a!==31||b!==41||
 L.counts.join()!=='256,2048,4096,8192,8192,8192,8192,8192')throw Error('lift/Smith census');
```

## Exact free-terminal points

At infinite precision the terminal width still has valuation eight, so an odd unit scales it to the published width. Inversely scaling the heights preserves every tile area. The terminal height is then forced by the exact product equality, and fixed-terminal uniqueness just proved applies. Thus all exact free-terminal points in these two odd-side counts form **one odd-unit scaling orbit** of the published point. The mod-(2^K) translation of all nonsource heights used to connect terminal fibers at finite precision disappears as an independent exact direction: its shift is required to lie in every (2^{K-8}mathbb Z_2).
