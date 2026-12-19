# Three CRT periods excluded for the fixed sixteen-hole conflict

For the exact same five tapes, sixteen holes and seam at 131 as the [prior bracket](gilbreath-sixteen-hole-spread-bracket.md), the lower spread bound rises from M=972,116,695,660,110 to **3M=2,916,350,086,980,330**. The existing verified upper bound remains 70,772,122,857,996,519,456. No tape order is required in the lower bound.

For each of the 349,920 relative low-wheel classes and each leftmost label, translate that label to zero. Each of the remaining starts below 3M is its canonical residue plus a digit 0,1,2 times M. Precompute the tape occupancy masks at 41,43,47,53 for each of those three digits. Every candidate is then rejected by OR of five masks at one of the four primes. This avoids reconstructing or scanning the augmented offset sets for each lift. Of 141,717,600 cases, 1,062,373 pass 41, 1,973 also pass 43, 31 also pass 47, and none passes 53. Cases with overlapping starts may be included harmlessly because all are rejected. All arithmetic for starts and the small CRT is within JavaScript's exact integer range.

```js
const out = (() => {
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const h=[[0,142],[0,150],[1,210],[0,162],[2,150],[1,234],[2,162],[4,200],[1,130],[0,82],[2,58],[2,190],[1,142],[1,150],[4,228],[3,126]], s=[0,76,26,129,5];
const lower=function(T,h,s){
const U=T.map((b,i)=>[...b,...h.filter(([j])=>j===i).map(([,x])=>x)]);
const levels=[];let M=131;
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
 const ms=U.map(b=>Array.from({length:p},(_,r)=>r).filter(r=>!b.some(x=>x%p===r)));
 const opts=(m,i)=>i===5?[m]:ms[i].flatMap(x=>opts([...m,(m[0]-x+p)%p],i+1));
 const vs=[...new Map(ms[0].flatMap(r=>opts([r],1)).map(v=>[[0,...v.slice(1)].join(),[0,...v.slice(1)]])).values()];
 let inv=1;while(M*inv%p!==1)inv++;
 levels.push({p,vs,M,inv});M*=p;
}
const Q=[41,43,47,53,59,61,67,71];
const boards=Q.map(p=>[p,(1n<<BigInt(p))-1n,U.map(b=>Array.from({length:p},(_,s)=>b.reduce((m,x)=>m|1n<<BigInt((x+s)%p),0n)))]);
const tally=Array(Q.length+1).fill(0);let best=3*M, wit=null, total=0, local=M, localD=null, vectors=0;
function rec(i,d){if(i===levels.length){
 vectors++;
 for(let left=0;left<5;left++){
 const u=d.map(x=>(x-d[left]+M)%M), ids=[0,1,2,3,4].filter(j=>j!==left);
 const b=u.slice(), step=boards.map(([p])=>M%p);
 const op=boards.map(([p,full,t],k)=>[full,t.map((row,j)=>Array.from({length:j===left?1:3},(_,l)=>row[(u[j]%p+l*step[k])%p]))]);
 const digits=[0,0,0,0,0];
 for(let i0=0;i0<3;i0++)for(let i1=0;i1<3;i1++)for(let i2=0;i2<3;i2++)for(let i3=0;i3<3;i3++){
 digits[ids[0]]=i0;digits[ids[1]]=i1;digits[ids[2]]=i2;digits[ids[3]]=i3;
 let k=0;for(;k<op.length;k++){const [full,t]=op[k];if((t[0][digits[0]]|t[1][digits[1]]|t[2][digits[2]]|t[3][digits[3]]|t[4][digits[4]])===full)break;}
 total++;tally[k]++;
 if(k===op.length){const a=b.map((x,j)=>x+M*digits[j]),v=Math.max(...a);if(v<best){best=v;wit=a;}}
 }
 }
 return;
}
const {p,vs,M:m,inv}=levels[i];for(const v of vs)rec(i+1,d.map((x,j)=>x+m*((v[j]-x%p+p)*inv%p)));
}
rec(0,s);return {M,local,localD,vectors,total,best,wit,Q,tally};
};

return lower(T,h,s);
})();
if(out.total!==141717600 || String(out.tally.slice(0,4))!=="140655227,1060400,1942,31" || out.wit!==null) throw Error("replay");
console.log(out);
```

This extends the exclusion across periods for the specified CRT geometry only. It is not a claim about actual consecutive prime windows. A more substantial extension can use the same tables as four-coordinate digit constraints, branching on partial ORs or joining allowed digit tuples from separate primes.
