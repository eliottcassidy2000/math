# The second Mondrian parity placement fails at the eleventh bit

The [ninth-bit census](https://github.com/eliottcassidy2000/math/blob/a476baca43f1818e106ae50a7506946ad6cd4d89/research/mondrian-24-first-dyadic-parity-obstruction-mod512.md) leaves two placements. [Gauss's tenth-bit result](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) shows both still lift modulo 1024, each with a unique valuation word, and separately proves positive real uniqueness. The spurious odd-width support {8,9,11,13} is already impossible **modulo 2048**. An eight-tile linear certificate on tiles **6 through 13** witnesses the obstruction. The published placement is thus the only first-bit placement of the given type lifting through eleven bits on the fixed named contact diagrams. No assertion about other diagrams or tile-count minimality follows.

## Where the certificate lives

Use the published normalization (width 16128, height 6600, area 256·17325). Call the width valuations v_i and height valuations h_i=8−v_i. The normalized signed side units are x_i=w_i/2^v_i and y_i=hside_i/2^h_i; divisibility and the prescribed exact valuations make them odd. Mod 1024 asks x_i y_i=17325 mod 4, and the next modulus asks the same mod 8.

For each axis we find a maximum spanning tree of the potential graph, weighting its tile edges by that axis's valuation and including a virtual edge of higher weight joining both terminals. In the difference of any two potential assignments with fixed terminals, the virtual edge has zero difference. Along each other tree edge of weight k the difference is a multiple of 2^k. These tree increments are independent and sufficient: a non-tree edge of weight k has a tree path whose weights are all ≥k, so every edge of the graph has the required divisibility. Removing one tree edge gives its cut-indicator basis vector, scaled by 2^k. Hence later calculations use 12+11 lattice coordinates, regardless of the raw coordinate modulus.

Choose one base vector with all normalized units odd. The other such vectors differ by twice this lattice, as exact valuations require congruence of normalized units modulo 2. Extending one normalized unit bit always changes the normalized area equation by the same linear map: at tile i its row is (Δx_i+Δy_i) mod 2 in the tree-coordinate basis. This follows by expanding the product, since x_i and y_i are odd and the quadratic correction is beyond the next bit. The two valuation words have rank 15, so there are 256 choices for that first tree-coordinate bit satisfying normalized area mod 4. This is a count in the parameter chart, not the raw mod-1024 contact-coordinate count of 2^80.

For the other placement, sum the eight normalized product equations on tiles 6–13. Every column of the unit-bit correction matrix has even sum on this set. For **all 256** surviving first-bit choices, the residual sum on these eight tiles is 4 mod 8, rather than zero. No next-bit choice can change it. The published valuation word passes the same lift test and has the existing integer realization. The replay records both the 256 branch checks and the common invariant, not just an empty set from a black-box solve.

## Reproduction

The fixed arrays reproduce the named contact diagrams. The first-bit enumeration and valuation search are from the cited ninth- and tenth-bit tests; below we begin from their two uniquely determined valuation words and independently build seed potentials, lattice and obstruction.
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

const W=supports(V,H,4),Y=supports(H,V,6);
const variants=[V,H].map(G=>{const a=vertices(G);return [G.map(e=>e.map(t=>a.indexOf(t))),a.length]});
function consistent(E,n,levels,B){
 for(let k=0;k<=8;k++){
   let a=Array.from({length:n},()=>[]);
   a[0].push([n-1,(B>>k)&1]);a[n-1].push([0,(B>>k)&1]);
   for(let e=0;e<24;e++)if(levels[e]>=k){
     const [u,v]=E[e],f=+(levels[e]===k);
     a[u].push([v,f]);a[v].push([u,f]);
   }
   const b=Array(n).fill(-1);
   for(let j=0;j<n;j++)if(b[j]===-1){
    b[j]=0;const q=[j];for(let i=0;i<q.length;i++)for(const [v,f] of a[q[i]]){
     let w=b[q[i]]^f;if(b[v]===-1){b[v]=w;q.push(v)}else if(b[v]!==w)return false;
    }
   }
 }
 return true;
}
const pairs=W.flatMap(w=>Y.filter(y=>!(w&y)).map(y=>[w,y]));


const units=17325;
function linear(v){
 const [E,n]=variants[0],[F,m]=variants[1];
 let basis=new Map(), rank=0;
 const key=(side,node,k)=>1n<<BigInt(side===0?n*k+node:10*n+m*k+node);
 const M=10*(n+m);
 function add(mask,b){
  while(mask){const t=mask&-mask;if(basis.has(t)){let [a,c]=basis.get(t);mask^=a;b^=c;}else{basis.set(t,[mask,b]);rank++;return true;}}
  return b===0;
 }
 for(const [G,N,l,B,s] of [[E,n,v,16128,0],[F,m,v.map(k=>k<0?-1:8-k),6600,1]]){
  for(let k=0;k<=9;k++)if(!add(key(s,0,k),0)||!add(key(s,N-1,k),(B>>k)&1))return null;
  for(let i=0;i<24;i++) if(l[i]>=0){
   const [a,b]=G[i],h=l[i];
   for(let k=0;k<=h;k++)if(!add(key(s,a,k)^key(s,b,k),+(k===h)))return null;
  }
 }
 for(let i=0;i<24;i++)if(v[i]>=0){
  const [a,b]=E[i],[c,d]=F[i],k=v[i],h=8-k;
  let expr=key(0,a,k)^key(1,c,h)^key(0,a,k+1)^key(0,b,k+1)^key(1,c,h+1)^key(1,d,h+1);
  if(!add(expr,(units>>1)&1))return null;
 }
 let s=0n;
  for(const [t,[a,b]] of [...basis].sort(([a],[b])=>a>b?-1:1)){
   let r=(a^t)&s,g=b;while(r){g^=1;r&=r-1n;}
   if(g)s|=t;
  }
  const decode=(d,n)=>Array.from({length:n},(_,i)=>Array.from({length:10},(_,k)=>Number((s&key(d,i,k))!==0n)<<k).reduce((a,b)=>a+b,0));
  return {rank,free:M-rank,X:decode(0,n),Y:decode(1,m)};
}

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
const vals=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];
function go(v){
 const base=linear(v);base.X[base.X.length-1]=16128;base.Y[base.Y.length-1]=6600;const X0=V0.map(([a,b],i)=>(base.X[b]-base.X[a])/2**v[i]),Y0=H0.map(([a,b],i)=>(base.Y[b]-base.Y[a])/2**(8-v[i]));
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
 const witness=(1<<13)-(1<<5), parity=n=>{let b=0;for(;n;n&=n-1)b^=1;return b};
 const rival=v[7]===0;
 if(rival&&cols.some(z=>parity(syn(...z)&witness)))throw Error('witness not invariant');
 for(let k=0;k<5;k++){let ns=[],passed=0;const q=2**k;for(const [x,y] of states){
   let s=0;for(let i=0;i<24;i++){const d=x[i]*y[i]-17325;if(d%(2*q)!==0)throw Error('prior');s|=((d/(2*q))&1)<<i;}
   if(rival&&k===1&&parity(s&witness)!==1)throw Error('missing obstruction');
   const [r,x0]=step(s,0);if(r)continue;passed++;
   if(ns.length>320000)return {counts,compatible,tooMany:true,base};
   for(let z of K){let m=z^x0;let xx=x.slice(), yy=y.slice();for(let j=0;j<cols.length;j++)if(m>>j&1)for(let i=0;i<24;i++){xx[i]+=2*q*cols[j][0][i];yy[i]+=2*q*cols[j][1][i];}
     ns.push([xx,yy]);}
 }states=ns; counts.push(ns.length);compatible.push(passed);if(!states.length)break;}
 return {counts,compatible,base};
}
return vals.map(go);
}
const T=run();
if(T[0].counts.join()!=='256,0'||T[1].counts.join()!=='256,2048,4096,8192,8192')throw Error('modular lift');
```
