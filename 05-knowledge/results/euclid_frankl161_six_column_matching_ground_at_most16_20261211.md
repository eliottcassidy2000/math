# Frankl 161: six-column matching forces projected ground at most 16

In the same antichain, no-triple, seven-edge projected branch with two degree-77 witnesses, [Shannon’s certificate](https://github.com/eliottcassidy2000/math/commit/ea73d47fc8e390eb14d00696920e159d1492caba) leaves only the six-active-column matching and g=14,...,19. The additional **marked-row capacity constraint** below, combined with an inactive-incidence ledger, excludes g=17,18,19. The three smaller cases and lower active counts remain open, and there is no improvement to the universal bound.

## Missing double rows cost slots

Use s=64−g. Let c and Z be the actual numbers of cheap and expensive common extra exterior masks, respectively. Let D be the actual number of extra doubly marked rows, beyond the forced edge table and shell. D>=Z; each singleton fiber has exactly s−D remaining rows. For any *extra singleton-marked* exterior containing a full matching edge, joining the opposite singleton row over that edge forces a double over the same exterior: the exterior must be one of the at most g−2 co-singletons or must correspond to one of the D extra double rows. The other singleton exteriors are independent in the three-pair matching and have exterior rank at least two.

For each such independent exterior, fill each one of the three pairs in turn. This gives three distinct extra double rows with exactly one full pair, all outside the edge table and shell. If the inactive trace is empty, at least two singleton pairs were occupied to begin with, so filling one leaves at least one occupied singleton. Otherwise the edge-table exception cannot occur. At least two active coordinates are still missing, so none is a shell co-singleton. Each output has at most three preimages (blank, left, right in the filled pair). The number of possible independent singleton exteriors is therefore at most D. Altogether there are at most g−2+2D different extra singleton exteriors. A singleton exterior can be used in both fibers only if it is one of the c+Z known common exteriors. Consequently
```
D >= D0 := max(Z, ceil((s-(g-2))/3), ceil((2s-g+2-c-Z)/4)).
c+Z+D0 <= s.
```

The marked count is 2s−D, so the previous row cap becomes 156−g+c+B−(D−Z), before also removing any fictitious edge-containing unmarked slot over an independent X mask. In particular use D0 to get a necessary row test.

## Combine active and inactive loads

Let R=g−8. The old six-active degree surplus over the cap is bounded below by
```
6(13+2g+2c−B)−3 min(c,6)−456 + 4A + I,
```
where A is selected expensive-mask active occupancy and I is independent-row active occupancy. On the R inactive points the analogous bound is
```
R(2g−1+2c−B)−3 min(c,R)−76R + 4A0+I0.
```
Start here with g from the shell and one from the full witness-free exterior, and subtract at most R times the missing-row slack. Sum the two surpluses with weights 4 and 1. The smaller row slack from the extra D0−Z doubles increases this combined bound by (24+R)(D0−Z); the exact extra marked rows could only strengthen it.

Use the same blank-last compressed local tables as Shannon. The replay keeps z, a *lower bound* on forced expensive masks, distinct from the actual Z, which ranges independently from z up to floor((s−c)/2). Within each projection class take the number of real masks certified by its compressed cardinality. These account for z distinct edge-containing masks, with the active occupancy floors used in the older proof. At an inactive trace of size r the certified inactive variable incidence is r(4z+b), where b is the number of independent rows in that trace. For any additional expensive common mask (among the Z−z):
- if it contains an edge, its three marked rows and potential unmarked slot cost at least 8 times the active weight;
- if it is independent, its three marked rows cost at least 6 times the smaller point weight (the singleton exterior has rank at least two), and the impossible edge-containing unmarked slot tightens missing-row slack by one. That tightening contributes 6 times the active weight plus R times the inactive weight.

Thus the additional weighted charge is at least the lesser of these two costs per mask. It is valid to use this charge while relaxing the preliminary row test by not deducting the independent slots there. The certificate does not confuse lower-bound signature counts with actual common exteriors.

The exact minimum combined surplus is 34, 130, 286 for g=17,18,19 respectively, already positive under these relaxations.

## Exact replay

This adapts Shannon's exact 980-downset generation, retaining the least weighted variable charge for each (certified z, exact B). The options of each inactive trace are added with multiplicities binom(R,r). At the terminal test, actual Z and actual cheap count c are allowed to range over all their relaxed possibilities.
```js
function matchingWeights(){
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const C=Array.from({length:27},(_,i)=>[i%3,(i/3|0)%3,i/9|0]).sort((a,b)=>a.reduce((x,y)=>x+y)-b.reduce((x,y)=>x+y));
const id=new Map(C.map((v,i)=>[v.join(),i]));
const need=C.map(v=>v.reduce((a,x,i)=>{if(x){let w=v.slice();w[i]--;a|=1<<id.get(w.join());}return a;},0));
const types=Array.from({length:6},()=>new Map());
function gen(i,S,bank,fl){
 if(i===27){
   const P=Array.from({length:7},(_,k)=>new Set(bank.map(v=>v.filter((_,j)=>k>>j&1).join())));
   const n=bank.length;
   for(let kind=0;kind<6;kind++){
    const k=kind===0?3:kind===1?2:kind===2?1:0;if(fl<k)continue;
    let z=0,a=0;
    for(let K=0;K<7;K++){
      if(!K&&[0,4,5].includes(kind))continue;
      let p=P[K].size;
      if(kind===5&&pop(K)===1)p=+P[K].has("2");
      z+=p;a+=p*(kind===0?6-pop(K):Math.max(k,6-2*pop(K)));
    }
    let rem=n,occ=0;for(let j=k;j<=3;j++){const q=Math.min(rem,[1,6,12,8][j]);occ+=j*q;rem-=q;}
    const key=100*z+n, now=types[kind].get(key)??Infinity;
    types[kind].set(key,Math.min(now,4*a+occ));
   }
   return;
 }
 gen(i+1,S,bank,fl);
 if((S&need[i])===need[i]){bank.push(C[i]);gen(i+1,S|1<<i,bank,Math.min(fl,C[i].filter(x=>x!==2).length));bank.pop();}
}
gen(0,0,[],3);return types;
}
function checkWeight(g,w,v,types){
 const R=g-8,s=64-g,base=1024;
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);};
 let D=new Map([[0,0]]);
 for(let r=0;r<=R;r++){
   const kind=r===0?0:r===R?5:r===R-1?4:r===1?1:r===2?2:3;
   const opts=[...types[kind]].map(([k,u])=>{let z=Math.floor(k/100),b=k%100;return [z,b,w*u+v*r*(4*z+b)];});
   for(let j=0;j<Math.min(s>>1,choose(R,r));j++){
    const N=new Map(D);
    for(const [k,a] of D){const z=k>>10,b=k&1023;
     for(const [zz,bb,aa] of opts)if(z+zz<=s>>1){
      const l=base*(z+zz)+b+bb;
      const value=a+aa;if(value<(N.get(l)??Infinity))N.set(l,value);
     }
    }D=N;
   }
 }
 let best=Infinity, witness;
 for(const [k,a]of D){
  const z=k>>10,b=k&1023;
  for(let c=0;c<=Math.min(g-2,s-2*z);c++){
 for(let Z=z;Z<=Math.floor((s-c)/2);Z++){
   const de=Math.max(Z,Math.ceil((s-(g-2))/3),Math.ceil((2*s-g+2-c-Z)/4));
 if(c+Z+de>s||156-g+c+b-de+Z<154)continue;
   const l= w*(6*(13+2*g+2*c-b)-3*Math.min(c,6)-456+6*(de-Z))
          +v*(R*(2*g-1+2*c-b)-3*Math.min(c,R)-76*R+R*(de-Z))+a+Math.min(8*w,6*Math.min(w,v)+6*w+R*v)*(Z-z);
   if(l<best){best=l;witness={z,Z,b,c,a,de};}
   }
  }
 }return [best,witness];
}
const T=matchingWeights();
const got=[17,18,19].map(g=>checkWeight(g,4,1,T)[0]);
if(JSON.stringify(got)!=="[34,130,286]")throw Error(got);
console.log(got);
```
