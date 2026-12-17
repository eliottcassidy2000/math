# The 24-piece Mondrian rival survives ten bits, but not positivity

Follow-up to the [ninth-bit parity sieve](https://github.com/eliottcassidy2000/math/blob/a476baca43f1818e106ae50a7506946ad6cd4d89/research/mondrian-24-first-dyadic-parity-obstruction-mod512.md) and [Hardy's distinction between a constraint and a read](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cc16e6807864163a82c0e2e62f1dbca4569de6/research/mondrian-24-second-bit-lifts-and-exact-clean-banks.md). Both parity placements have modular realizations at modulus 1024. Each now retains **one** valuation profile and **2^80** marked coordinate assignments. The alternative nevertheless cannot be realized with positive side lengths on these fixed directed contact graphs.

## Tenth bit: the unit part couples the axes linearly once

For a fixed surviving valuation word k (width) and 8−k (height), let the first nonzero bit of a side be normalized to bit zero. The area unit is 17325≡1 (mod 4). Thus the two unit factors modulo 4, each 1 or 3, must be the same. If the edge runs from potential A to B and its valuation is k, the second bit of its unit is

    B_(k+1) XOR A_(k+1) XOR A_k .

Lower digits cancel; the borrow between k and k+1 is exactly A_k because bit k differs. Write this relation on both axes plus the valuation equalities/inequalities and prescribed endpoint bits, and solve the joint GF(2) system. Its variables are contact potential bits, not arbitrary coordinate differences. The exhaustive valuation search gives:

| Odd widths | Valuation words at 512 | Valuation words at 1024 | Coordinates at 1024 |
|---|---:|---:|---:|
| 8, 9, 11, 13 | 441 | 1 | 2^80 |
| 11, 12, 14, 18 (published) | 157 | 1 | 2^80 |

## Positive rectangle: no second solution on the fixed directed contact diagram

Take any two positive solutions with identical width terminal values and common normalized area A>0; call their widths w,w' and heights h,h'. The vector w−w' is the gradient of the difference of width potentials with zero boundary. The vector h−h' has zero divergence at interior vertices of the same graph. The incidence pairing therefore gives

    0 = Σ_i (w_i−w'_i)(h_i−h'_i)
      = −A Σ_i (w_i−w'_i)²/(w_i w'_i).

Each denominator is positive, hence every width agrees, and then so does every height. Connectedness and boundary pinning fix the potentials themselves. This uses actual positivity (and fixed directed incidences), not small residues, congruence counting or rigidity of tile-label automorphisms. In particular the modular rival cannot be any positive realization of this diagram, though the argument says nothing about a different diagram or about nonpositive real or 2-adic solutions. Compare the distinction with [affine wall and unlabeled-contact rigidity](https://github.com/eliottcassidy2000/math/blob/711a8d774814c98ecbbabc47628ee2201857a6ba/research/mondrian-24-affine-forbidden-ratios-and-contact-rigidity.md).

## Exact replay for the finite calculation

```js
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

let nodes=0;function solve(w,y){
 const v=Array.from({length:24},(_,i)=>(w>>i)&1?0:(y>>i)&1?8:-1);
 const ok=()=>consistent(...variants[0],v,16128)&&consistent(...variants[1],v.map(k=>k<0?-1:8-k),6600);
 if(!ok())return null;
 function search(){
  nodes++;let x=-1,menu=[];
  for(let e=0;e<24;e++)if(v[e]<0){
    let d=[];
    for(let k of [5,4,3,6,2,7,1]){v[e]=k;if(ok())d.push(k)}
    v[e]=-1;
    if(!d.length)return false;
    if(x===-1||d.length<menu.length){x=e;menu=d;}
  }
  if(x<0)return true;
  for(let k of menu){v[x]=k;if(search())return true;}
  v[x]=-1;return false;
 }
 return search()?v:null;
}

function countAxis(E,n,lev,B){
 let freedom=0;
 for(let k=0;k<=8;k++){
  const p=Array.from({length:n},(_,i)=>i);
  function root(j){while(j!==p[j])j=p[j];return j}
  p[n-1]=0;
  for(let i=0;i<24;i++)if(lev[i]>=k){const [u,v]=E[i];p[root(u)]=root(v)}
  freedom+=new Set(p.map((_,i)=>root(i))).size-1;
 }
 return 1n<<BigInt(freedom);
}
function coupled(v){
 const [X,nx]=variants[0],[Y,ny]=variants[1], piv=new Map;
 const bit=(axis,i,k)=>1n<<BigInt((axis?nx+i:i)*10+k);
 function add(row,f){
  while(row){let m=row&-row;let q=piv.get(m);if(q){row^=q[0];f^=q[1]}else{piv.set(m,[row,f]);return true}}
  return !f;
 }
 for(let a=0;a<2;a++){
  const n=a?ny:nx,B=a?6600:16128;
  for(let k=0;k<10;k++)if(!add(bit(a,0,k),0)||!add(bit(a,n-1,k),(B>>k)&1))return false;
 }
 for(let i=0;i<24;i++){
  const k=v[i],l=8-k,[a,b]=X[i],[c,d]=Y[i];
  for(let j=0;j<=k;j++)if(!add(bit(0,a,j)^bit(0,b,j),+(j===k)))return false;
  for(let j=0;j<=l;j++)if(!add(bit(1,c,j)^bit(1,d,j),+(j===l)))return false;
  if(!add(bit(0,a,k+1)^bit(0,b,k+1)^bit(0,a,k)^bit(1,c,l+1)^bit(1,d,l+1)^bit(1,c,l),0))return false;
 }
 return 1n<<BigInt(10*(nx+ny)-piv.size);
}
let found=[];
for(const [w,y] of pairs){
 const v=Array.from({length:24},(_,i)=>(w>>i)&1?0:(y>>i)&1?8:-1);
 const ok=()=>consistent(...variants[0],v,16128)&&consistent(...variants[1],v.map(k=>k<0?-1:8-k),6600);
 if(!ok())continue;
 let layout=0n, val=0, up=0, layoutsUp=0n;
 function walk(){
  let x=-1,menu=[];
  for(let e=0;e<24;e++)if(v[e]===-1){
    let d=[];
    for(let k=1;k<=7;k++){v[e]=k;if(ok())d.push(k)}
    v[e]=-1;
    if(!d.length)return;
    if(x===-1||d.length<menu.length){x=e;menu=d;}
  }
  if(x<0){
   val++;const x=coupled(v);if(x){up++;layoutsUp+=x;}layout+=countAxis(...variants[0],v,16128)*countAxis(...variants[1],v.map(k=>8-k),6600);return;
  }
  for(let k of menu){v[x]=k;walk()}
  v[x]=-1;
 }
 walk();if(val)found.push([w,y,val,layout.toString(),up,layoutsUp.toString()]);
}
console.log(found);
```
