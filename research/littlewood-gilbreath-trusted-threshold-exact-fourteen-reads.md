# One trusted span threshold saves exactly one Gilbreath row read

Use the established forward 46-gap frontier, half-gap alphabet 1 through 5, wheel 3/5/7, and the prescribed third absolute-difference row. Without span information the [minimum bank size is 15](./littlewood-gilbreath-exact-fifteen-pin-frontier-inverse.md). Supplying exact span 292 [saves three reads](https://github.com/eliottcassidy2000/math/blob/8f84ad8018f559d4b8f2bfe6f9f7ebff6bac1f0c/research/weil-gilbreath-trusted-span-optimal-twelve-row-reads.md). Supplying just the trusted bit **span ≥292** instead gives an exact minimum of **14 additional third-row reads**. In particular a 13-read threshold bank not containing any of the exact-span optima is impossible too.

An optimal bank is `2, 3, 7, 10, 12, 14, 16, 19, 26, 30, 31, 36, 38, 42` (zero-based). The local four-input inverse walk, pruning a branch only when its remaining gaps can never reach 292 or when it fails a supplied read or a wheel, uses 11,800 nodes and returns exactly the two known forward tapes. Their common span 292 is not supplied to the walk.

The lower bound uses 38 mismatch sets. Each has a concrete nonreference witness found by the replay with span at least 292, so every successful bank must hit each set. The hitting search exhausts 2,762 branches to rule out 13. To verify a mismatch set, retain all reads outside it, require a nonempty discrepancy somewhere, and use a memo of failed states. Future decisions depend only on the current length, the last three gaps, the actual prefix offset (not only its wheel residue, because a span bound is active), the occupied wheel masks, and whether a discrepancy has occurred. The same proof is valid for noiseless adaptive reading: the two targets give identical third-row answers and the same threshold bit; any rival matching every read on their accepting path follows that path.

This is a conditional inverse theorem on a finite wheel, not prime adjacency or an upper bound on actual prime gaps. It does not contradict the noisy one-bit-span work, which gives all or almost all 43 row entries and asks a different question.

## Exact replay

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
     const xx=x+2*(a+1);if(P.span&&(xx+2*(45-i)>292||xx+10*(45-i)<292)||P.threshold&&xx+10*(45-i)<292)continue;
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
function rival(e){
 const pins=W.map((_,i)=>e.includes(i)), memo=Array.from({length:46},()=>new Set());let n=0;
 function rec(i,h,x,R,S,U,miss){
  if(x+10*(46-i)<292)return null;if(i===46)return miss||null;
  const k=((((h*461+x)*8+R)*32+S)*128+U)*2+Number(Boolean(miss));if(memo[i].has(k))return null;n++;
  for(let a=0;a<5;a++){
   const dv=i>=3&&T[5*h+a]!==W[i-3];if(dv&&pins[i-3])continue;
   const y=x+2*(a+1),r=R|1<<(y%3),s=S|1<<(y%5),u=U|1<<(y%7);if(r===7||s===31||u===127)continue;
   const found=rec(i+1,(h*5+a)%125,y,r,s,u,dv?miss|bits[i-3]:miss);if(found)return found;
  }
  memo[i].add(k);return null;
 }const R=rec(0,0,0,1,1,1,0n);return {e,n,R:R?repr(R):null};
}const E=[[42],[10],[3],[1,2],[8,12],[12,16],[16,18],[15,19],[14,18],[27,28,30],[31,37,41],[31,37,39],[34,36,37],[38,39,41],[4,7,9],[7,8,9],[23,24,25,26],[25,26,29,30],[6,16,23,24],[32,33,34,35,36],[2,4,6,11,13,14,16,22,24,35,37,38,40],[2,4,6,11,13,14,16,22,24,31,32,33,34],[0,1,6,8,11,13,14,16,22,24,35,37,38,40],[0,1,6,8,11,13,14,16,22,24,31,32,33,34],[0,1,4,6,8,16,20,24,25,26,27,29,35,37,39,41],[2,4,6,11,13,14,16,22,24,25,26,27,28,29,31,35],[0,1,6,8,11,13,14,16,22,24,25,26,27,28,29,31,35],[2,4,6,11,13,14,16,22,23,25,26,27,28,35,37,38,40],[2,4,6,11,13,14,16,22,23,25,26,27,28,31,32,33,34],[2,4,5,6,7,11,16,20,24,25,26,27,29,35,37,39,41],[2,4,6,9,11,14,16,20,24,25,26,27,29,35,37,39,41],[0,1,4,6,8,16,17,21,22,23,25,26,27,28,35,37,39,41],[0,1,6,8,11,13,14,16,22,23,25,26,27,28,35,37,38,40],[2,4,8,13,14,15,17,21,22,23,25,26,27,28,35,37,39,41],[0,1,6,8,11,13,14,16,22,23,25,26,27,28,31,32,33,34],[2,4,6,11,13,14,16,17,20,22,23,25,26,27,28,29,31,35],[2,4,8,13,14,16,17,19,21,23,25,26,27,28,35,37,39,41],[0,1,6,8,11,13,14,16,17,20,22,23,25,26,27,28,29,31,35]], B=[2,3,7,10,12,14,16,19,26,30,31,36,38,42];
const mask=A=>A.reduce((x,i)=>x|bits[i],0n);
for(const d of E){const hit=rival(W.map((_,i)=>i).filter(i=>!d.includes(i)));if(!hit.R||!hit.R.every(i=>d.includes(i)))throw Error("unverified lower witness");}
const h=hm(E.map(mask),mask(B)); if(h.stopped||pop(h.best)!==14)throw Error("lower bound");
const A=walk({threshold:true,pins:W.map((_,i)=>B.includes(i))},43,100000);
if(A.capped||A.S.length||A.count!==2)throw Error("upper bound");
return [E.length,h.count,A.n,A.count,B];}
console.log(replay());
```
