# The cap-ten guard has an exact multi-erasure law

For the [six cap-ten patterns](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md), extend [Hadamard’s cap-eight law](https://github.com/eliottcassidy2000/each-problem/blob/bc3a0c866fa24dda7f602183657514fd752c8e67/gilbreath/gap-eight-many-erasure-guard-budget.md). Keep the forced odd-prime checks through 41 and keep parity unerased. Every one of the 161 omitted even sites within the interior and two 10-unit collars must have t different odd-prime witnesses, to tolerate t−1 arbitrary erasures.

- At t=3 the exact additional counts are 155,155,154,154,155,155.
- At every t≥4 they are 161t−332,161t−331,161t−332,161t−332,161t−331,161t−332.

Starting demands after the old checks are max(0,t−old) at each site. Paying one new prime per unit demand is the singleton baseline. A new shared prime cannot exceed 235 because an even difference between sites is at most 470, and a shared odd prime divides half that difference. For each prime up to 235 one residue group may be used, and it may not hit a marked prime site. Hence each such prime saves no more than the size of its largest useful group minus one relative to singleton payment. At t=3 the baseline is 220,220,219,219,220,220 and the maximum possible common saving is 65 in each case. At t≥4 every old count is at most four and their sums are 265,265,266,266,265,265. The raw largest-group saving is 67,66,66,66,66,67. The replay verifies that these bound calculations are achieved simultaneously by compatible choices of largest groups at t=3 and t=4. The t=4 certificate is unchanged for higher t; any residual demand can be covered by independent singleton checks with distinct primes above 235. CRT gives a guarded progression, not actual primality of the protected sites.

~~~js
const V=[[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,212,216,224,234,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,426,432,440,444,450],[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,212,216,224,234,240,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,432,440,444,450],[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,216,224,234,240,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,426,432,440,444,450],[0,6,10,18,24,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,210,216,226,234,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450],[0,6,10,18,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,210,216,226,234,238,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450],[0,6,10,18,24,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,216,226,234,238,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450]];

const prime=(p)=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(q=>p%q);
function prep(H){
 const O=Array.from({length:236},(_,i)=>2*i-10).filter(x=>!H.includes(x));
 const ps=Array.from({length:234},(_,i)=>i+2).filter(prime);
 const old=O.map(x=>ps.filter(p=>{
   if(p===2||p>41)return false;
   const R=new Set(H.map(y=>y%p));let a=0;while(R.has(a))a++;return (x%p+p)%p===a;
 }).length);
 const groups=ps.filter(p=>p>41).map(p=>{
   const S=new Set(H.map(x=>x%p)),g=Array.from({length:p},()=>[]);
   for(let i=0;i<O.length;i++){const r=(O[i]%p+p)%p;if(!S.has(r))g[r].push(i);}
   const m=Math.max(...g.map(A=>A.length));return {p,m,g:g.filter(A=>A.length===m)};
 }).filter(a=>a.m>=2).sort((a,b)=>a.g.length-b.g.length);
 return {O,old,groups,adv:groups.reduce((s,g)=>s+g.m-1,0),oldsum:old.reduce((a,b)=>a+b,0)};
}
function solve(H,t){
 const d=prep(H),C=d.old.map(a=>t-a);let calls=0,timeout=false;
 function go(i){
  if(++calls>500000){timeout=true;return false;}if(i===d.groups.length)return true;
  for(const g of d.groups[i].g)if(g.every(j=>C[j]>0)){
     for(const j of g)C[j]--; if(go(i+1))return true;
     for(const j of g)C[j]++;if(timeout)return false;
  }return false;
 }
 const ok=C.every(x=>x>=0)&&go(0);return {oldsum:d.oldsum,O:d.O.length,top:Math.max(...d.old),adv:d.adv,G:d.groups.length,t,ok,calls,timeout};
}


function lower(H,t){
 const d=prep(H),C=d.old.map(a=>Math.max(0,t-a));
 const primes=Array.from({length:194},(_,i)=>42+i).filter(prime);
 const B=primes.map(p=>{
   const S=new Set(H.map(x=>x%p)),L=Array.from({length:p},()=>[]);
   d.O.forEach((x,i)=>{const r=(x%p+p)%p;if(!S.has(r)&&C[i])L[r].push(i);});
   const g=L.filter(u=>u.length>=2),max=g.reduce((a,b)=>Math.max(a,b.length-1),0);
   return {p,g,max};
 }).filter(x=>x.max);
 const init=B.reduce((a,b)=>a+b.max,0);
 B.sort((a,b)=>a.g.filter(g=>g.length===a.max+1).length-b.g.filter(g=>g.length===b.max+1).length);
 const residual=C.reduce((a,b)=>a+b,0);
 function solve(budget){
  let calls=0,timeout=false;
  function go(i,loss){
    if(++calls>2000000){timeout=true;return false;}if(i===B.length)return true;
    const {g,max}=B[i];
    for(const l of g){
      const u=l.filter(j=>C[j]>0),d=max+1-u.length;
      if(d>loss||u.length<2)continue;
      for(const j of u)C[j]--;if(go(i+1,loss-d))return true;
      for(const j of u)C[j]++;if(timeout)return false;
    }
    return loss>=max&&go(i+1,loss-max);
  }
  return {ok:go(0,budget),calls,timeout};
 }
 const records=[];for(let delta=0;delta<=20;delta++){
  const w=solve(delta);records.push(w);if(w.ok||w.timeout)return {t,residual,init,delta,cost:w.ok?residual-init+delta:null,records};
 }
 return {t,residual,init,records};
}

for(let i=0;i<6;i++){
 const a=lower(V[i],3),b=solve(V[i],4);
 if(a.delta!==0||a.cost!==[155,155,154,154,155,155][i]||!b.ok||b.O!==161||b.top!==4||
    b.oldsum+b.adv!==[332,331,332,332,331,332][i])throw Error('cap ten certificate');
}
~~~
