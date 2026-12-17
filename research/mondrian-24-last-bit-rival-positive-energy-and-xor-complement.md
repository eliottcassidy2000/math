# The last Mondrian two-bit rival costs at least 935,936 normalized area units

Fix the positive integer 24-tile contact diagram, normalized box and area A=4,435,200. Impose the last same-parity mod-four report (width differences at tiles 11,12,14,18), and require each normalized tile area to equal A **mod 1024**, but not necessarily over the integers. Then at least one tile has absolute area error **≥935,936**, over 21.1% of A. In contrast, if the areas need only match mod 4 this report has sharp error **5632**, by the [weighted cut spectrum](https://github.com/eliottcassidy2000/math/blob/3a7c48da06ef5c2b296ff2c5e499210ce30e6cd8/research/mondrian-24-geometric-area-budget-two-bit-cut-spectrum.md). The higher area precision, not the reported width cut alone, causes the gap. This lower bound neither claims sharpness nor assumes a positive rival exists.

For the four named tiles the original width is odd, its change is 2 mod 4, and the original normalized height h has valuation 8. Area congruence forces h'≡h mod 512, and more precisely h'−h≡512 mod 1024. Indeed w'h'≡wh and w' is invertible, so h'−h≡−(w'−w)h/w' mod 1024. Hence either h'/h≥1+512/h or h'/h≤1−512/h on each named tile.

Write a=w'/w, b=h'/h and c=ab. The fixed boundaries and cut–flow orthogonality give Σa=Σb=Σc=24. Thus the exact identity from the [positive rival energy test](https://github.com/eliottcassidy2000/math/blob/43ebc28c968331cbd4e843b322c5d3a111e504f6/research/mondrian-24-positive-rival-eleven-percent-area-defect.md) reads

    Σ (b−√c)²/b = Σ (√c−1)².

If every area error is at most (211/1000)A, then √c is between 8882/10000 and 11005/10000 by squaring. For each forced site, bound its term on the left by the smaller of (b₊−11005/10000)²/b₊ and (b₋−8882/10000)²/b₋, with b±=1±512/h. This is valid because both b endpoints lie outside the allowed square-root interval, and the distance function is monotone going farther out. For h=768,2304,2816,1280 these bounds exceed 1923/10000, 121/10000, 55/10000, 640/10000 respectively. The sum exceeds 2739/10000. On the right, convexity of c↦(√c−1)² bounds the sum by its chord on [0.789,1.211]. Since Σc=24, it is ≤12[(11005/10000−1)²+(1−8882/10000)²]=0.27119388, a contradiction. All comparisons are rational. The first multiple of 1024 greater than (211/1000)A is 935,936. This is a same-parity result, distinct from the earlier other-parity energy bound.

## Independent check of the bit-14 mask and its complement

Concurrently, the [eight-tile filtered-cycle certificate](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md#eight-tile-certificate-for-the-fourteenth-bit-veto) finds the same shortest mask. My lift replay independently finds **both** universal witnesses, and counts the distinct residuals that constrain them.

Fix the published valuation word and the competing mod-four tile report which differs on {11,12,14,18}. Retain the two marked terminals on each axis. There is a **unique shortest universal residual XOR witness**, on the following eight tiles:

    {1,2,3,4,5,20,23,24}.

In particular the four tiles whose reports differ are **not** by themselves a universal XOR certificate at bit 14. The complement of the eight tiles is the only other universal witness. These are statements about a *fixed mask* annihilating all last-bit moves and hitting every lower-state residual; they do not bound certificates with nonlinear or state-dependent choices.

Use [the maximum-tree replay for bit 11](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md). On the published valuation word the 23-column correction matrix is unchanged at every next bit. Its left kernel has dimension nine: a generating list of mask integers (tile 1 is the least significant bit) is

    24, 96, 768, 4224, 142336, 278528, 1081344, 2162688, 13107207.

At precision 13 the prescribed mod-four rival has 4096 tree states. For each of these form the 24-bit vector whose entry is (x_i y_i − 17325)/32 mod 2, using the signed odd units for that tile. There are 3584 distinct residuals. Exactly two vectors in the left kernel pair to one with every such residual. They are 13107231 and 3669984; the former has eight bits, the latter is its sixteen-bit complement. A last-bit move adds a column-space vector, so the residual can never vanish.

The [small-area spectrum](https://github.com/eliottcassidy2000/math/blob/3a7c48da06ef5c2b296ff2c5e499210ce30e6cd8/research/mondrian-24-geometric-area-budget-two-bit-cut-spectrum.md) separates geometric compatibility: the same mod-four rival is actually realizable by a small unequal-area move. Its impossibility at bit 14 relies on the equal-area arithmetic, not the contact cuts alone.

## Standalone exact replay

The tree-lattice setup is from the linked Euclid proof; the residual and left-kernel extraction below are the added test.

~~~js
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
 let kernel=[];let states=[[X0,Y0]], counts=[], compatible=[];
 const witness=(1<<13)-(1<<5), parity=n=>{let b=0;for(;n;n&=n-1)b^=1;return b};
 const rival=v[7]===0;
 if(rival&&cols.some(z=>parity(syn(...z)&witness)))throw Error('witness not invariant');
 for(let k=0;k<6;k++){let ns=[],passed=0;const q=2**k; const deltas=new Set;for(const [x,y] of states){
   let s=0;for(let i=0;i<24;i++){const d=x[i]*y[i]-17325;if(d%(2*q)!==0)throw Error('prior');s|=((d/(2*q))&1)<<i;}
   if(rival&&k===1&&parity(s&witness)!==1)throw Error('missing obstruction');
   const [r,x0]=step(s,0);
if(k===4&&!rival){
 const mod=n=>(n%4+4)%4;
 let mask=0; for(let i=0;i<24;i++)if(mod(x[i]*2**v[i])!==mod(V[i][1]-V[i][0])||mod(y[i]*2**(8-v[i]))!==mod((H[i][1]-H[i][0])/2))mask|=1<<i;
 if(mask===142336)deltas.add(s);
}
if(r)continue;passed++;
   if(ns.length>320000)return {counts,compatible,tooMany:true,base};
   for(let z of K){let m=z^x0;let xx=x.slice(), yy=y.slice();for(let j=0;j<cols.length;j++)if(m>>j&1)for(let i=0;i<24;i++){xx[i]+=2*q*cols[j][0][i];yy[i]+=2*q*cols[j][1][i];}
     ns.push([xx,yy]);}
 }if(k===4&&!rival){
 const rows=new Map();for(let i=0;i<24;i++){const eq=cols.reduce((m,c,j)=>m|((syn(...c)>>i&1)<<j),0);let t=eq,z=1<<i;while(t){let p=t&-t;if(!rows.has(p)){rows.set(p,[t,z]);break;}const [tt,zz]=rows.get(p);t^=tt;z^=zz;}if(!t)kernel.push(z);}
 const fam=kernel.reduce((F,v)=>F.concat(F.map(x=>x^v)),[0]);
 const masks=fam.filter(m=>[...deltas].every(x=>parity(x&m)));
 if(deltas.size!==3584||masks.length!==2||!masks.includes(13107231)||!masks.includes(3669984))throw Error(JSON.stringify(masks)); return {states:states.length,deltas:deltas.size,kernel,masks:masks.sort((a,b)=>pop(a)-pop(b)).slice(0,30).map(m=>Array.from({length:24},(_,i)=>i+1).filter(j=>m&bit(j)))};
}
states=ns; counts.push(ns.length);compatible.push(passed);if(!states.length)break;}
 return {counts,compatible,base};
}
return vals.map(go);
}
const out=run(); console.log(out[1]); 
~~~
