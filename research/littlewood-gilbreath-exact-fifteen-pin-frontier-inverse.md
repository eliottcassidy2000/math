# Fifteen third-row pins are necessary and sufficient on the cap-ten Gilbreath frontier

Improve the [inclusion-minimal 16-pin bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6b4d3587e4342d356ea4fb7dc749e7d4a0579a0c/concepts/local-update-global-read/gilbreath-frontier-sixteen-row-three-pins.md) to the **exact minimum of 15**. Keep the same problem: 46 positive even gaps capped at 10, admissibility on 3,5,7, no endpoint-span pin, and agreement with specified entries of the forward frontier's third absolute-difference row of half-gaps. The known two tapes differ only at offset 78/82, both with span 292.

An optimal bank of zero-based positions is
```
2,3,9,10,12,14,15,18,23,27,30,31,34,38,42
```
The third-row inverse walk visits 7,387 nodes and finishes with exactly those two tapes. This is not the distinct fixed-span, whole-wheel erasure problem.

## Lower certificate

For each of the 38 explicit index sets D in the replay, an admissible rival tape disagrees with the target third row at exactly D. A successful bank must hit each D. To verify each rival, pin the complement of D and run the same four-input local walk, stopping at the first actual disagreement. In the certificate all first returned disagreements have support exactly D. To prove that the 38 sets have no hitting set of size 14, recursively select any still-unhit set and branch on which of its positions is read; at every node the number of pairwise disjoint remaining sets in any greedy packing is a lower bound on additional reads. The exact search takes 8,362 branches with that pruning. This is a cardinality lower bound, not a greedy deletion claim.

These are offset tapes passing a finite wheel, not known occurrences on consecutive primes. The theorem does not find the row from the final apex. Its point is to separate the number of *named shallow reads* needed for this conditional inverse from the unresolved prime-adjacency condition.

## Exact JavaScript replay
```js
function replay(){
const W=[3,3,3,2,1,1,0,0,0,0,1,1,2,1,0,0,0,0,1,0,0,0,0,3,3,3,3,3,3,0,0,3,3,3,3,0,3,3,0,0,0,0,3];
const T=new Uint8Array(625);
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d);T[125*a+25*b+5*c+d]=Math.abs(Math.abs(x-y)-Math.abs(y-z));}
const bits=Array.from({length:46},(_,i)=>1n<<BigInt(i));
const bit=(x,i)=>Boolean(x&bits[i]);
const pop=m=>{let n=0;while(m){m&=m-1n;n++;}return n};
const low=m=>m&(-m);
const repr=m=>bits.flatMap((q,i)=>m&q?[i]:[]);
function walk(P, limit, maxNodes=2e7, witness=false){
 const mods=P.primes??[3,5,7], f=mods.map(p=>(1<<p)-1);
 const H=Array.from({length:461},(_,x)=>mods.map(p=>1<<(x%p)));
 let n=0, count=0,S=new Set(),capped=false;
 const m0=mods.map(()=>1);
 function rec(i,h,x,M,miss,K){
   if(++n>maxNodes){capped=true;return true;}
   if(i===46){count++;if(witness&&miss){S.add(miss);return true;}S.add(miss);return false;}
   for(let a=0;a<5;a++){
     const xx=x+2*(a+1);if(P.span&&(xx+2*(45-i)>292||xx+10*(45-i)<292))continue;
     let k=K,mm=miss;if(i>=3&&T[5*h+a]!==W[i-3]){if(P.pins&&P.pins[i-3])continue;if(++k>limit)continue;mm|=bits[i-3];}
     let bad=false,L=[];for(let j=0;j<f.length;j++){const val=M[j]|H[xx][j];if(val===f[j]){bad=true;break;}L.push(val);}if(bad)continue;
     if(rec(i+1,(h*5+a)%125,xx,L,mm,k)&& (capped||witness))return true;
   }
   return false;
 }
 rec(0,0,0,m0,0n,0);return {n,count,S:[...S].filter(Boolean),capped};
}
function minimize(S){const sorted=[...new Set(S)].sort((a,b)=>pop(a)-pop(b));let out=[];for(const m of sorted)if(!out.some(n=>(m&n)===n))out.push(m);return out;}
function hm(S,upper){
 let best=upper,count=0, stopped=false;
 function rec(S,chosen,k){
 if(++count>1e6){stopped=true;return;}
 if(!S.length){best=chosen;return;}
 let D=0n,L=0;for(const s of S)if(!(s&D)){D|=s;L++;}
 if(k+L>=pop(best))return;
 const E=repr(S[0]).map(i=>bits[i]);E.sort((a,b)=>S.filter(x=>x&b).length-S.filter(x=>x&a).length);
 for(const b of E){if(stopped)break;rec(S.filter(x=>!(x&b)),chosen|b,k+1);}
 }
 rec(S,0n,0);return {best,count,stopped};
}
const D=[[42],[10],[3],[1,2],[8,12],[12,16],[16,18],[15,19],[14,18],[27,28,30],[31,37,41],[31,37,39],[34,36,37],[38,39,41],[1,4,7,9],[0,4,7,9],[0,7,8,9],[23,24,25,26],[25,26,29,30],[31,32,35,36],[1,6,16,23,24],[0,2,16,23,24],[18,21,22,33,34,40],[14,21,22,33,34,40],[4,6,9,11,16,23,24],[18,21,22,33,35,36,37],[21,22,23,25,26,38,39],[21,22,23,33,35,40,41],[25,26,27,28,33,34,40],[14,21,22,33,35,36,37],[24,26,27,28,29,33,35,36,37,39,41],[24,26,27,28,29,33,35,36,37,38,40],[2,4,6,11,13,14,16,23,25,35,36,37],[0,1,6,8,11,13,14,16,23,25,35,36,37],[2,4,6,11,13,14,16,17,20,21,22,23,25],[0,1,6,8,11,13,14,16,17,20,21,22,23,25],[2,4,6,11,13,14,16,22,24,25,26,27,28,29],[0,1,6,8,11,13,14,16,22,24,25,26,27,28,29]];
const bank=[2,3,9,10,12,14,15,18,23,27,30,31,34,38,42];
const mask=E=>E.reduce((m,i)=>m|bits[i],0n);
const buf=b=>Array.from({length:43},(_,i)=>bit(b,i));
const B=mask(bank);
const upper=walk({pins:buf(B)},43);
if(upper.capped||upper.count!==2||upper.S.length)throw Error("upper");
for(const E of D){
 const r=walk({pins:buf(mask(E)^((1n<<43n)-1n))},43,20000000,true);
 if(r.capped||r.S.length!==1||r.S[0]!==mask(E))throw Error("missing witness "+E);
}
const lower=hm(D.map(mask),B);
if(lower.stopped||pop(lower.best)!==15)throw Error("lower");
return [upper.n,upper.count,D.length,lower.count,bank];}
console.log(replay());
```
