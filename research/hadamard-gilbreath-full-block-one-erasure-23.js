'use strict';
// Forced block 968183..968209 in the two-anchor mod-4 wheel through 2909.
// Full reconstruction, as opposed to the nine-check target-only result:
// https://github.com/eliottcassidy2000/math/blob/ccd628892825154e0c444a31af077455a5c329f6/research/hadamard-gilbreath-anchor-mixed-pareto-and-erasure-nine.md
// With one suppressed site assertion, precisely two undominated banks:
// (15 positive primes,8 composite exclusions) or (14,9), each unique.

const seq=[14957561,14957573,14957581,14957633,14957653,14957681,14957699,14957729,14957737,14957741,14957759,14957771,14957801,14957809,14957821,14957827,14957837,14957849,14957863,14957893,14957897,14957947,14958007,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127,14958131];
const word=[0,0,0,0,0,0,1,0,0,0,1,0,0,1,0,1,0,0,1,0,1,0,1,1,1];
const truth=new Set([14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957893,14957897,14957947,14958017,14958019,14958029,14958037,14958043,14958049,14958059,14958061,14958103,14958107,14958127]);
const rivals=[14957573,14957581,14957653], T=1n<<1n,N=word.length;
const B=[0n,0n];for(let k=0;k<N;k++)B[word[k]]|=1n<<BigInt(k);


const trueSeq=[...truth].sort((x,y)=>x-y);
function robust(forbid,E){
 let M=new Map([["open",[{m:Array.from({length:E+1},()=>[1n,0n]),p:0,c:0,n:1,w:[],x:[]}]]]),peak=0;
 for(let x of seq){const a=B[(x>>1)&1],next=new Map;
  function add(o){const key=o.m.flat().join(","),R=next.get(key)||[];
   let z=R.find(v=>v.p===o.p&&v.c===o.c);if(z){z.n+=o.n;return;}
   if(R.some(v=>v.p<=o.p&&v.c<=o.c))return;
   next.set(key,[...R.filter(v=>!(o.p<=v.p&&o.c<=v.c)),o]);}
  for(const R of M.values())for(const o of R){let shifted=o.m.map(([g,b])=>{let i=trueSeq.indexOf(x),d=g&a&~(i<0?0n:1n<<BigInt(i));return [(g&a&~d)<<1n,((b&a)|d)<<1n];});
   add({...o,m:o.m.map(([g,b],i)=>[g|shifted[i][0],b|shifted[i][1]])});
   if(truth.has(x))add({...o,p:o.p+1,w:[...o.w,x],m:shifted.map(([g,b],i)=>i?[g|o.m[i-1][0],b|o.m[i-1][1]]:[g,b])});
   else add({...o,c:o.c+1,x:[...o.x,x],m:o.m.map(([g,b],i)=>i?[g|shifted[i-1][0],b|shifted[i-1][1]]:[g,b])});
  }
  M=next;peak=Math.max(peak,M.size);
 }
 const e=1n<<BigInt(N),ans=new Map();
 for(const R of M.values())for(const o of R)if((o.m[0][0]&e)&&!(o.m[E][1]&e)){let z=ans.get(o.p+","+o.c);if(z){z.n+=o.n;continue;}ans.set(o.p+","+o.c,o);}
 const a=[...ans.values()];return {E,peak,frontier:a.filter(o=>!a.some(v=>v!==o&&v.p<=o.p&&v.c<=o.c)).sort((a,b)=>b.p-a.p).map(({m,...o})=>o)};
}
const all=[robust(new Set(rivals),0), robust(new Set(rivals),1)];

const got=all[1].frontier.map(({p,c,n})=>[p,c,n]);
if(JSON.stringify(got)!==JSON.stringify([[15,8,1],[14,9,1]]))throw Error("robust frontier");
console.log(JSON.stringify(all,null,2));
