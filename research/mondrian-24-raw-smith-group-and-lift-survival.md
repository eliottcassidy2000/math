# The raw Mondrian lift group and its survival clock

Work on the published fixed-terminal 24-tile diagram, with the box 16128 by 6600 in width and half-height units. Retain four odd widths and six odd half-heights and require the common normalized area modulo 2^K. The [all-depth count](https://github.com/eliottcassidy2000/math/blob/f3ccc12fcd784e991c4f121ae751edb459a5dbd6/research/mondrian-24-all-depth-internal-lift-count-by-smith-linearization.md) is 2^85 from bit 13, but a plateau does not mean those specific assignments persist.

**At every K≥16 the whole fiber is a translate of the kernel of the raw area Jacobian.** Its 2-adic Smith exponents, including the seven zeroes, are
```
0,0,0,0,0,0,0,1,1,2,2,3,4,4,5,5,6,7,8,8,8,9,12.
```
At K=15 only half of the genuine fiber lies in that affine linear chart. In particular the normalized unit-coordinate Smith exponents (whose sum is 13) do not by themselves describe the full raw lifting group.

Translation identifies each high fiber with a finite abelian group. The number of its residue assignments that survive **h more exact bits** is
```
2^(85−Σ min(h,e_i)).
```
For h=0,1,…,12 the exponents of these survivor counts are
```
85,69,55,43,32,23,16,10,5,3,2,1,0.
```
Each surviving assignment has exactly 2^16 immediate successors. So although the total count stays constant, **only 1 in 65,536** of the assignments lifts even one bit. After twelve extra bits only the published residue survives, at any high starting precision.

## From a nonlinear fiber to a raw kernel

For a tile with original length pair (w,h), the raw Jacobian row is h·Δw + w·Δh, where each side difference is a contact-potential difference. Delete the last tile row because the box-area sum is constant for potentials with the terminals pinned. Exact 2-power Smith elimination on the remaining 23 by 23 matrix gives the displayed exponents, which sum to 85.

At K≥17 the normalized-chart dominance proof in the linked all-depth note places every genuine solution in this raw affine kernel. The same conclusion at K=16 follows by lifting the published valuation vector through normalized precision m=7: every passing lifted row has vanishing raw linear residual at that precision. At K=15, m=6, exactly 4096 of 8192 normalized vectors pass the same additional test. The 72 free high bits do not affect either residual. Because the raw kernel already has size 2^85 at all K≥16, inclusion plus cardinality gives *equality*, with no extra hypotheses on the raw linear solutions.

In Smith coordinates the delta in a direction of exponent e is a multiple of 2^(K−e). Reduction from K+h to K therefore multiplies that direction's parameter by 2^h. This proves the survival formula and the branching count. It is a statement about residue assignments, not about positive integer box representatives.

## Which coordinates carry the long loss?

For each named coordinate, the maximum denominator exponent in the corresponding row of the rational inverse Jacobian is its exact loss e: the coordinate increment is always divisible by 2^(K−e), and all residues satisfying that single-coordinate condition occur. With the coordinate labels of the published drawing (full heights used only as labels), the width losses in increasing label order are
```
0,3,5,4,8,0,9,3,6,8,12,10
```
and the half-height losses are
```
11,11,11,11,11,11,11,11,11,8,11.
```
In particular the full twelve-bit loss is carried by width contact 12663. Width contacts 768 and 5376 are exactly pinned at the reported modulus. The inverse calculation below uses cofactor valuations, giving a second check of determinant valuation 85.

## Replay

```js
function raw(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const xs=vertices(V).slice(1,-1),ys=vertices(H).slice(1,-1);
function row(i){
 const [x,u]=V[i],[y,v]=H[i];
 return [...xs.map(k=>((u===k)-(x===k))*(v-y)/2),...ys.map(k=>((v===k)-(y===k))*(u-x))].map(BigInt);
}
const M=Array.from({length:23},(_,i)=>row(i));const md=1n<<32n, red=x=>(x%md+md)%md;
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
return S;
}
function losses(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const xs=vertices(V).slice(1,-1),ys=vertices(H).slice(1,-1);
function row(i){
 const [x,u]=V[i],[y,v]=H[i];
 return [...xs.map(k=>((u===k)-(x===k))*(v-y)/2),...ys.map(k=>((v===k)-(y===k))*(u-x))].map(BigInt);
}
const M=Array.from({length:23},(_,i)=>row(i));
function det(a){
 const A=a.map(r=>r.slice());let p=1n,sg=1n;
 for(let k=0;k<A.length-1;k++){
  if(!A[k][k]){let h=A.findIndex((r,i)=>i>k&&r[k]);if(h<0)return 0n;[A[k],A[h]]=[A[h],A[k]];sg=-sg;}
  const d=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(d*A[i][j]-A[i][k]*A[k][j])/p;
  for(let i=k+1;i<A.length;i++)A[i][k]=0n;p=d;
 }
 return sg*A.at(-1).at(-1);
}
function v(a){if(!a)return Infinity;let z=0;for(;!(a&1n);a>>=1n)z++;return z;}
const N=M.length,dv=v(det(M));
let E=Array.from({length:N},(_,j)=>dv-Math.min(...Array.from({length:N},(_,i)=>v(det(M.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j)))))));
return [dv,xs,ys,E];

}
function chart(){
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
 let states=[[X0,Y0]], counts=[], compatible=[], linear=[];
 for(let k=0;k<8;k++){let ns=[],passed=0;const q=2**k;for(const [x,y] of states){
   let s=0;for(let i=0;i<24;i++){const d=x[i]*y[i]-17325;if(d%(2*q)!==0)throw Error('prior');s|=((d/(2*q))&1)<<i;}
   const [r,x0]=step(s,0);if(r)continue;passed++;
   if(ns.length>320000)return {counts,compatible,tooMany:true,base};
   for(let z of K){let m=z^x0;let xx=x.slice(), yy=y.slice();for(let j=0;j<cols.length;j++)if(m>>j&1)for(let i=0;i<24;i++){xx[i]+=2*q*cols[j][0][i];yy[i]+=2*q*cols[j][1][i];}
     ns.push([xx,yy]);}
 }states=ns;counts.push(ns.length);linear.push(states.filter(([x,y])=>x.every((a,i)=>((a-X0[i])*Y0[i]+(y[i]-Y0[i])*X0[i])%(4*q)===0)).length);compatible.push(passed);if(!states.length)break;}
 if(states.some(([x,y])=>x.some((a,j)=>(a-X0[j])%32!==0)||y.some((b,j)=>(b-Y0[j])%32!==0)))throw Error('branch missed actual disk');return {counts,linear};
}
const v=[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8];
return go(v);
}
const S=raw(), [v,x,y,E]=losses(), a=chart();
if(S.join()!=='0,0,0,0,0,0,0,1,1,2,2,3,4,4,5,5,6,7,8,8,8,9,12'||v!==85||
 E.join()!=='0,3,5,4,8,0,9,3,6,8,12,10,11,11,11,11,11,11,11,11,11,8,11'||
 a.linear.join()!=='256,256,2048,2048,4096,4096,8192,8192'||
 a.counts.join()!=='256,2048,4096,8192,8192,8192,8192,8192')throw Error('raw Smith / chart onset');
```
