# Disjoint-support certificates for eight and fifty normalized /512 times

For the normalized nine-mover family from [fifth-grid clearance](https://github.com/eliottcassidy2000/math/blob/a081152a4cd39bccf72b1c2adfebc856b95f69a5/research/lonely-runner-nine-mover-five-dyadic-grid-clearance.md), the [sharp margin study](https://github.com/eliottcassidy2000/math/blob/821d18f7bbb3d652fdd737bf475704146c4bfd49/research/lonely-runner-fifth-grid-sharp-margin-fixed-bank-fifty.md) found exact fixed-bank budgets eight at 40/512 and fifty at 41/512. This independent certificate replaces the hitting-set lower-bound search with pairwise disjoint literal supports of admissible lifts.

At 40 the packing consists of four singleton supports and four pairs. At 41 it has 36 singleton supports and 14 further disjoint sets. Every fixed bank must hit each support. The replay validates each support by finding a complete speed tuple with exactly that support, and verifies a successful bank of the same size. The threshold difference is 1/512. Failure of the four lower grids is tested at 1/16; the strengthened margin applies only to the fifth grid. The banks are fixed in normalized coordinates; the common odd speed dilation must also be carried into the time coordinates.

## Exact certificate
```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}

const bank={"40":[41,59,69,87,169,187,197,215],"41":[11,15,25,29,39,41,45,47,51,53,55,57,59,69,73,75,77,81,83,87,89,99,103,113,117,125,131,139,143,153,157,167,169,173,175,181,183,187,197,199,201,203,209,211,215,217,227,231,241,245]};
const forced={"40":[59,69,187,197],"41":[11,15,25,29,39,47,53,55,59,69,73,75,81,89,99,103,113,117,139,143,153,157,167,175,181,183,187,197,201,203,209,217,227,231,241,245]};
const pack={"40":[[41,181],[25,215],[169,241],[87,103]],"41":[[135,173],[83,249],[121,169],[7,41],[65,87],[45,147],[123,211],[63,215],[51,205],[77,179],[111,131,137,185],[3,9,17,19,199],[71,119,125,145],[57,237,239,247,253]]};
const bit=t=>1n<<BigInt((t-1)/2);
const mask=A=>A.reduce((s,t)=>s|bit(t),0n);
const S=seed();
if(S.length!==6)throw Error('seed count');
const times=Array.from({length:128},(_,i)=>2*i+1);
for(const d of [40,41]){
 const M=Array.from({length:512},(_,v)=>mask(times.filter(r=>canonical(v*r,512)>=d)));
 const wanted=forced[d].map(t=>[t]).concat(pack[d]).map(mask), seen=new Set;
 const B=mask(bank[d]);let used=0n,count=0;
 for(const x of wanted){if(x&used)throw Error('lower support overlap');used|=x;}
 if(wanted.length!==bank[d].length)throw Error('bounds differ');
 for(const V of S){
  function walk(i,x){
   if(i===15){if(!(x&B))throw Error('uncovered lift');if(wanted.includes(x))seen.add(x);count++;return;}
   walk(i+1,x&M[V[i]]);
   walk(i+1,x&M[V[i]+256]);
  }
  walk(0,(1n<<128n)-1n);
 }
 if(count!==196608||seen.size!==wanted.length)throw Error('missing lower witness');
}
```
