# Affine quotient of the 31-site mixed completions

The [62,000 labeled completions](https://github.com/eliottcassidy2000/math/blob/f7237b4c5ef0b01a5df60b68425adf4e660069c3/research/tournament-31-three-mersenne-leaves-exact-steiner-completion.md) give **68 affine equivalence classes** of the progression-maximal Steiner systems, not of all Steiner systems under arbitrary permutations. Of these, 66 classes have trivial affine stabilizer and two have stabilizer of order three. Neither reflection nor the order-five doubling preserves any completed system up to translation.

First quotient by translation, leaving 2,000 normalized triples. Every nonidentity multiplier g∈F₃₁* has exactly one center when an affine representative (x↦gx+b) preserves the configuration. A normalized translation class fixed by g has a unique translated representative fixed by pure multiplication by g: translation changes b by (1−g) times its displacement. Equivalently, each centered fixed triple corresponds to one quotient fixed point. Translations act freely because they move the distinguished 1-step start.

The action permutes three clocks. If g preserves each clock, independently list its centered fixed leaves in each clock and test their joint completion. Otherwise g acts as a 3-cycle on the clocks, so pick a first-clock leaf stable under g³, and the other two are its named g and g² images. These tests are necessary and sufficient since the completion is unique. The center replay below finds only two nonidentity multipliers with any fixed points, 5 and 25; each fixes 20 normalized states. Thus Burnside gives (2000+20+20)/30=68. The 20 fixed states belong to the same unique order-three subgroup and are partitioned into two classes of size ten; all other actions are free and give 66 classes of size thirty.

## Center replay
```js
const N=31, A=Array.from({length:5},(_,i)=>2**i);
const pm=(u)=>u.map((x,i)=>[x,u.slice(0,i).concat(u.slice(i+1))]).flatMap(([x,v])=>v.length?pm(v).map(y=>[x,...y]):[[x]]);
const O=pm(A.slice(1)).map(p=>[1,...p]);
const canon=x=>Math.min(x,N-x);
const ex=[];for(let u=1;u<=15;u++)if(!ex.some(v=>A.some(a=>canon(v*a%N)===u)))ex.push(u);
const cyc=(v,p,t)=>{const z=[];for(const x of p){z.push(t);t=(t+v*x)%N;}return z;};
const cycles=v=>O.flatMap(p=>Array.from({length:N},(_,j)=>cyc(v,p,j)));
const T=ex.map(cycles),X=T[0].filter((_,i)=>i%N===0),Y=T[1],Z=T[2];
const vm=a=>a.reduce((s,x)=>s|(1<<x),0);
const e=a=>a.map((x,j)=>[x,a[(j+1)%5]]);
const es=T.map(u=>u.map(e));
const zms=Z.map(vm);
const G=new Uint32Array(N),NN=new Uint32Array(N);const bit=x=>(1<<x)>>>0;const idx=b=>31-Math.clz32(b);
function add(s){for(const [u,v] of s){G[u]|=bit(v);G[v]|=bit(u);}}
function del(s){for(const [u,v] of s){G[u]^=bit(v);G[v]^=bit(u);}}
function ways(K,r){
 if(!r)return 1;let u=-1,v=-1,c=0,min=100;
 for(const [a,b] of K)if(G[a]&bit(b)){const h=G[a]&G[b];let k=0; for(let s=h;s;s&=s-1)k++;
 if(!k)return 0;if(k<min){min=k;u=a;v=b;c=h;if(k===1)break;}}
 let count=0;
 while(c){const b=c&-c;c^=b;const w=idx(b);const D=[[u,v],[u,w],[v,w]];
 del(D);count+=ways(K,r-1);add(D);}
 return count;
}

const EKey=s=>s.map(([a,b])=>31*Math.min(a,b)+Math.max(a,b)).sort((a,b)=>a-b).join(",");
const move=(s,g)=>s.map(([a,b])=>[a*g%N,b*g%N]);
const map=es.map(E=>new Map(E.map((s,i)=>[EKey(s),i])));
const eig=Array.from({length:30},()=>0);eig[0]=2000;
for(let g=2;g<=30;g++){
 const p=ex.map(u=>ex.findIndex(v=>A.some(a=>canon((a*v)%N)===canon((u*g)%N))));
 const process=(D)=>{for(const s of D)add(s);const q=ways(D.flat(),5);for(const s of D)del(s);if(q>1)throw Error(q);eig[g-1]+=q;};
 if(p[0]===0){
   const F=es.map(E=>E.filter(s=>EKey(s)===EKey(move(s,g))));
   for(const a of F[0])for(const b of F[1])for(const c of F[2])process([a,b,c]);
 }else{
   for(const a of es[0]){
     if(EKey(a)!==EKey(move(a,(g*g*g)%N)))continue;
     const D=[a];D[p[0]]=move(a,g);D[p[p[0]]]=move(D[p[0]],g);
     if(D.some((s,i)=>!map[i].has(EKey(s))))throw Error("not a leaf");
     process(D);
   }
 }
}
console.log({eig,orbits:eig.reduce((s,x)=>s+x,0)/30});

```
