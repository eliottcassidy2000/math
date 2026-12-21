# The order-three symmetry sieve for the uniform row-155 bank

The five-triple rotation studied [by Littlewood](https://github.com/eliottcassidy2000/math/blob/b16cb5f8a4d4e03c242d4ea31145cd4d3ef11622/research/littlewood-gilbreath-row155-order-three-symmetry-forces-120-clock.md) enforces a 120-distance clock. Here is the exact classification for the mod-3 test in the usual circuit-preserving relabeling group.

* Write a=0 or 1 for rotating three points of the marked four-circuit, l=0,1,2 for the number of anchored triples rotated, and f=0,1,2 for the number of free triples rotated. There are 17 nonidentity profiles. Within the group given by permutations within the classes and simultaneous anchor/shore exchange, each profile is a conjugacy class: cycle orientations are immaterial and the two anchored triples can exchange. An odd-order element cannot include the nontrivial shore exchange.
* The seven excluded profiles are **a=1 and (l≥1 or f=2)**. Each admits a signed combination of distances on fixed word pairs which is 0 modulo 3 on every invariant bank but whose coefficient sum is nonzero. Thus uniform separation in any of these classes must be a multiple of 120 (the existing modulus is 40), which rules out distance 2240 and leaves at most 2160.
* The other ten profiles pass even the **full pair-orbit linear test over the field with three elements**, not just its restrictions to fixed pairs. Passing allows arbitrary coefficients modulo 3 and does not certify a 0/1 bank, even at distance 2240.

The verification is a finite linear-algebra certificate. For each cut orbit and pair-orbit representative, count separations by the masks in the cut orbit. The uniform output has all components equal. Scaling by a unit reduces nonzero distance modulo 3 to the all-ones vector. Orbits of size three contribute zero to every fixed pair mod 3; the seven displayed witnesses also annihilate every fixed cut. This is why their support needs only fixed pairs even though the other profiles were checked against all pairs.

## Replay
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const U=Array.from({length:15},(_,i)=>C.indexOf(1<<i));
const triples=[[2,3,4],[10,13,14],[6,18,19],[1,11,12],[15,16,17]];
const table=[[1,0,2,[[5,0,-1],[8,0,-1],[8,5,1],[10,0,1],[10,8,-1],[13,0,1],[13,8,-1],[13,10,-1],[14,0,1]]],[1,1,0,[[5,0,1],[5,1,1],[8,0,1],[8,1,1],[8,5,-1],[11,5,1],[11,8,1],[12,5,1],[12,8,1],[15,5,1],[15,8,1],[16,5,1],[16,8,1],[17,5,1],[17,8,1]]],[1,1,1,[[5,0,1],[8,0,1],[8,5,-1],[15,5,1],[15,8,1],[16,5,1],[16,8,1],[17,5,1],[17,8,1]]],[1,1,2,[[5,0,-1],[6,0,-1],[6,5,1]]],[1,2,0,[[1,0,1],[5,0,1],[7,0,1],[7,1,1],[8,0,-1],[8,1,1],[8,5,1],[8,7,1],[9,1,1]]],[1,2,1,[[5,0,-1],[7,0,1],[7,5,1],[8,0,-1],[8,5,-1],[8,7,1],[9,5,1]]],[1,2,2,[[7,0,1]]]];
const p=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
const A=Array.from({length:32768},(_,i)=>i).filter(m=>C.reduce((s,x)=>s+p(x&m),0)===10);
if(A.length!==6004)throw Error("palette");
const key=(i,j)=>Math.min(i,j)*20+Math.max(i,j);
for(let a=0;a<2;a++)for(let l=0;l<3;l++)for(let f=0;f<3;f++){
 if(a+l+f===0)continue;
 const Z=[...triples.slice(0,a),...triples.slice(1,1+l),...triples.slice(3,3+f)];
 const g=C.map((_,i)=>i);
 for(const [i,j,k] of Z){g[i]=j;g[j]=k;g[k]=i;}
 const G=new Map(A.map(m=>[m,U.reduce((v,i,t)=>v|(p(m&C[g[i]])<<t),0)]));
 if(A.some(m=>!G.has(G.get(m))||C.some((x,i)=>p(x&G.get(m))!==p(C[g[i]]&m))))throw Error("not an action");
 const cert=table.find(T=>T[0]===a&&T[1]===l&&T[2]===f)?.[3];
 if(Boolean(cert)!==Boolean(a&&(l||f===2)))throw Error("profile");
 if(cert){
   if(cert.some(([i,j])=>g[i]!==i||g[j]!==j)||cert.reduce((s,x)=>s+x[2],0)%3===0)throw Error("bad dual");
   if(A.some(m=>G.get(m)===m&&cert.reduce((s,[i,j,w])=>s+w*p((C[i]^C[j])&m),0)%3!==0))throw Error("bad fixed cut");
   continue;
 }
 const seen=new Set(),D=[];
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(!seen.has(key(i,j))){
   D.push(C[i]^C[j]);
   for(let z=0,u=i,v=j;z<3;z++,u=g[u],v=g[v])seen.add(key(u,v));
 }
 const basis=[];seen.clear();
 function reduce(v,add){
   for(let i=0;i<v.length;i++)if(v[i]){
     if(!basis[i]){
       if(add){if(v[i]===2)for(let j=i;j<v.length;j++)v[j]=2*v[j]%3;basis[i]=v;}
       return false;
     }
     const q=v[i];for(let j=i;j<v.length;j++)v[j]=(v[j]+6-q*basis[i][j])%3;
   }
   return true;
 }
 for(const m of A)if(!seen.has(m)){
   const n=G.get(m),o=G.get(n);seen.add(m);seen.add(n);seen.add(o);
   reduce(D.map(x=>n===m?p(x&m):(p(x&m)+p(x&n)+p(x&o))%3),true);
 }
 if(!reduce(Array(D.length).fill(1),false))throw Error("unexpected exclusion");
}
```

This helps choose symmetry for a finite exact-bank search. It gives no proof of prime renewal, and does not move the unrestricted 56-period upper bound.
