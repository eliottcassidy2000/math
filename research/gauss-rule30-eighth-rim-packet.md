# Eighth Rule 30 rim packet: 175 bits

Extend [Kaczynski's five-through-seven stabilizer calculation](./rule30-rim-packet-permutation-group-five-six-seven-bits.md) and the [fourth-bit packet](./gauss-rule30-fourth-rim-packet.md). The unrestricted even-block full action on eight incoming rim difference bits has order 2^175. Exactly **175 bits** are necessary and sufficient for its interface when only evenness of the block length is known. This is not a fixed-length or actual-orbit memory bound.

For the base of states in increasing integer order, the orbit counts are:

    orbit size    1    2    4    8   16   32   64   128   256
    count       170   43   21   10    6    3    1     1     1

In particular the eighth-register extension has 86 independent binary directions over the seven-register quotient. The projection from eight to seven registers is onto because every lower-width letter lifts to an eighth-register letter and evenness is preserved. Its kernel consists of pure toggles of the eighth bit by a function of the seven lower bits. Composition adds such functions over F2, so this is genuinely an elementary abelian subspace of dimension 175−89, not just a logarithmic count. The total unstructured triangular budget would be 255 bits.

In the replay below the letters are computed directly from the difference of the two OR drives. The pair generators gA,Ag suffice with fixed g because AB=(Ag)(g²)^−1(gB). Each retained generator and all Schreier residues are in the group. The final closure pass tests every Schreier generator of the retained orbit transversal at every base point; being able to sift all of them proves the chain is complete, giving the product of the orbit sizes. Unlike an explicit list, this never loops over 2^175 actions. Use the [actual three-cell jump](./gauss-rule30-first-three-cell-dyadic-rim-jump.md) for a separate, concrete check on the role of individual output bits.

```js
function run(k){
const n=2**k,I=Uint16Array.from({length:n},(_,i)=>i), G=[];
const prod=(p,q)=>{const r=new Uint16Array(n);for(let i=0;i<n;i++)r[i]=q[p[i]];return r;};
const inv=p=>{const q=new Uint16Array(n);for(let i=0;i<n;i++)q[p[i]]=i;return q;};
const letter=r=>Uint16Array.from(I,s=>{let y=s;for(let j=1;j<=k;j++){
 const u=j===1?1:(s>>(j-2))&1,v=j<=2?j-1:(s>>(j-3))&1;
 y^=((u&(1^(r>>(j-1)&1)))^(v&(1^(r>>j&1)))^(u&v))<<(j-1);
}return y;});
function rebuild(){
 const T=[];
 for(let i=0;i<n;i++){
  const S=G.filter(([,j])=>j>=i).map(([p])=>p),O=[i],U=[];U[i]=I;
  for(let j=0;j<O.length;j++)for(const g of S){const x=O[j],y=g[x];if(!U[y]){U[y]=prod(U[x],g);O.push(y);}}
  T.push({S,O,U,V:U.map(inv)});
 }return T;
}
let T=rebuild();
function add(p,i=0){
 for(;i<n;i++){const u=p[i];if(u===i)continue;const v=T[i].V[u];
 if(!v){G.push([p,i]);T=rebuild();return true;}p=prod(p,v);}
 return false;
}
const base=letter(0);
for(let i=0;i<2**(k+1);i++){const g=letter(i);add(prod(g,base));add(prod(base,g));}
while(true){
 let more=false;
 outer:for(let i=0;i<n;i++){
  const {S,O,U,V}=T[i];if(O.length<2)continue;
  for(const x of O)for(const g of S){
   const a=U[x],b=V[g[x]];
   if(a.every((z,j)=>b[g[z]]===j))continue;
   if(add(prod(prod(a,g),b),i+1)){more=true;break outer;}
  }
 }
 if(!more)break;
}
const counts={};for(const {O} of T)counts[O.length]=(counts[O.length]??0)+1;
return {k,bits:T.reduce((s,t)=>s+Math.log2(t.O.length),0),counts,generators:G.length};
}
const x=run(8);
if(x.bits!==175 || Object.values(x.counts).reduce((a,b)=>a+b)!==256)throw Error(JSON.stringify(x));
console.log(x);
```
