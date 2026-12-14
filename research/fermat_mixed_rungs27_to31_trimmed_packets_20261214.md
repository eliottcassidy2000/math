# Trimmed packet witnesses past the mixed Fermat break

All small-prime slots and twelve marked large-prime slots are retained. Counts include the free slot 0. These are lower bounds, not optima; compare [the secondary-lag upper bounds](https://github.com/eliottcassidy2000/math/blob/2a11ae0053cb361007f677f05c8500bd763f0190/research/fermat_phase_mixed_rung25_exact_packets_20261214.md). The earlier all-packet construction [reached 409 at rung 26](https://github.com/eliottcassidy2000/math/commit/a9a74cc3e7c2c85fee3330c5f6acf1ff14235efb).

| Rung | Target distance | Complete packets before trim | Individual slots trimmed | Certified omissions |
|---|---:|---:|---:|---:|
|27|136667|53|3|422|
|28|136662|55|9|432|
|29|136657|57|18|439|
|30|136652|59|19|454|
|31|136647|61|25|464|

The construction uses two different grains. First choose packets to scatter excess capacity as evenly as possible. Then select individual slots to cover the named overfull edges; a row selected for trimming pays one unit on each overfull edge it crosses. Removing slots cannot hurt any other distance constraint. This last operation is not a packet read: at rung 27 the only 24 excessive comparisons have lag 8, with starts 1,2,3 modulo 8, and no two columns of this specific 53-packet deck hit all 24. Three slots suffice.

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}

const dk=[0];for(let h=1,q=4;h<=32;h++,q=4*q%p){let s=0;for(let x=0,z=0;x<p;x++,z=(z+q)%p)s+=R[x]^R[z];dk.push(s);}

const W={"27":{"D":136667,"reps":[68480,11701,53963,431,4748,17163,63037,6896,13735,11206,1028,41605,55205,41063,25529,55025,27584,20491,52298,30387,47307,13837,1724,41006,21630,16612,46804,8906,42023,55348,9552,37965,54202,2388,4280,15550,38971,8385,31203,32974,14564,26551,597,4153,257,17120,52273,67304,38208,27862,12771,37833,4070],"remove":[131855,71978,37351]},"28":{"D":136662,"reps":[26551,4280,1724,9552,8385,47307,4112,4961,27862,13435,68480,13837,1028,38971,13735,41605,52298,1070,41063,49106,37833,597,37965,27584,20491,11701,53963,38208,4070,55025,63037,53740,257,52273,31203,6896,8906,17163,4153,54202,17120,2388,22281,57869,431,16448,32974,46804,14564,24902,55348,97677,21630,16612,42023],"remove":[233114,259613,14564,58143,218010,53679,118293,237167,22029]},"29":{"D":136657,"reps":[4112,13735,4280,24902,18759,41063,16826,68480,597,11701,17120,37833,42023,55025,63037,9552,1028,41006,13837,57869,31203,13435,46804,32974,1187,97677,8906,20491,16448,1070,17163,49106,22281,6896,2388,4748,257,52298,41605,54202,4070,37965,53740,52273,1724,38208,38971,16612,27862,31181,47307,53963,55348,8385,26551,21630,67304],"remove":[174746,99431,242974,31203,166435,219434,107742,54743,117326,220437,248862,134862,230850,168092,56974,36333,107757,257565]},"30":{"D":136652,"reps":[4748,31203,97677,68480,52273,41006,22281,1070,54202,55348,38208,431,27862,41063,4153,257,42023,76345,52298,41605,32974,597,11701,53740,8385,46804,17120,4961,16448,4070,4112,17163,49106,1187,24902,8906,13735,67304,13837,37965,27584,6896,26551,37833,4280,9552,47307,2388,18759,53963,55025,21630,16826,63037,20491,1724,16612,38971,1028],"remove":[172917,180775,131681,107742,269429,220820,37309,225071,19844,156222,1724,110153,105678,37965,257351,107010,208558,269216,187424]},"31":{"D":136647,"reps":[52298,597,13435,68480,21630,4961,26551,16826,16612,49106,27584,1724,31181,52273,4280,6896,31203,67304,8385,55025,4112,13837,54202,27862,76345,1028,41605,17163,20491,16448,55205,38208,97677,4748,46804,63037,17120,37965,22281,37833,9552,57869,53963,32974,24902,11701,38971,2388,53740,257,4070,4153,55348,1070,18992,47307,1187,13735,431,8906,42023],"remove":[173308,67304,248210,13697,130863,249275,31203,101075,134862,93402,124724,66448,44125,17163,99608,192213,257351,172917,101260,251896,55205,194360,269429,178114,144054]}};
for(const [k,o] of Object.entries(W)){
 const deck=o.reps.flatMap(x=>packet(x,8)), out=new Set(o.remove);
 const S=deck.filter(x=>!out.has(x)), V=S.map(bit);
 if(new Set(deck).size!==deck.length||deck.some(x=>!x||old.has(x))||
    o.remove.some(x=>!deck.includes(x))||out.size!==o.remove.length)throw Error("illegal");
 let min=p; const E=[];
 for(let h=1;h<=32;h++)for(let j=0;j<64;j++){
  const base=dk[h]+(h%4?1211:0);
  min=Math.min(min,base-V.reduce((s,b)=>s+(b[j]^b[(j+h)%64]),0));
  if(k==="27"&&base-deck.reduce((s,x)=>s+(R[C[j]*x%p]^R[C[(j+h)%64]*x%p]),0)<o.D)E.push([h,j]);
 }
 if(min!==o.D)throw Error("distance");
 if(k==="27"){
  if(E.length!==24||E.some(([h,j])=>h!==8||![1,2,3].includes(j%8)))throw Error("overfull edges");
  const M=deck.map(x=>E.reduce((s,[h,j],i)=>s|((R[C[j]*x%p]^R[C[(j+h)%64]*x%p])<<i),0));
  if(M.some(a=>M.some(b=>(a|b)===(1<<24)-1)))throw Error("two-slot trim exists");
 }
 console.log(k,S.length+1,min);
}
```
