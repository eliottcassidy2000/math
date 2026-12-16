# Mod-7 neutral seventh gaps improve the repair rate to 9/52

The [sharp six-gap method](https://github.com/eliottcassidy2000/math/blob/4de22e2f2321097f0221a0422760f81a5eed9426/research/gilbreath-six-gap-shared-seams-sharp-four-per-twenty-three.md) stops at 4/23. A universal wheel tape now needs at most **floor(9(n−2)/52)** repairs for each eligible n-letter word, n≥2, for either common unit-difference residue. The rate is sharp within the class that allows runs of length at most six and the neutral seventh gaps defined below. It does not give a bound on consecutive prime runs.

## The seventh gap can return the entrance phase

In a seven-gap clean run with successive differences c d_1,…,c d_6 (d_i=±1 and c=1 or 2), the ith new point is the entering point plus 2i times the initial half-gap plus the cumulative correction. At 7 the last point is congruent to the entering point plus **2c(6d_1+5d_2+⋯+d_6)**. The first six points rule out at most six of seven possible starting gaps. Thus the run works from *every* nonzero entrance exactly when the displayed weighted sum is zero mod 7. If nonzero, the negative of that displacement is one forbidden entrance regardless of starting gap. At p≥11 all seven coefficients are units and seven excluded values cannot block the entire field. Use the mod-5 observer to select seams, apply the neutrality guard at each length-seven run, and freeze these cuts for CRT just as before.

At prime 5 keep the last five signs in addition to the two letter tags, ages, and normalized marked costs. On a free move from age six to seven, use the current sign plus those five signs to check neutrality. A cheaper younger age still dominates: until the older path next cuts, the younger path need not cross the age-six threshold at all. After a cut their ages coincide. The starting states are the same four letter pairs with age one and no history. Padding earlier signs has no effect because the guard only runs after six real signs.

The finite observer has 6,174 states. Its normalized max-plus vector repeats at transition counts **83 and 135**, with absolute increment **9**. Directly 52·maxCost≤9t throughout that prefix, with equality at t=52 and 104. Periodicity proves the bound for all t and gives the sharp coefficient for the announced restricted grammar. The older six-only extremal obstruction is therefore not an obstruction to the neutral extension. The next generalization is to admit seven-gap runs with one forbidden entrance by keeping a common mod-7 phase across the whole sequence, not choosing the entrance over again at each run.

The [six-gap transfer ledger](https://github.com/eliottcassidy2000/math/blob/4de22e2f2321097f0221a0422760f81a5eed9426/research/gilbreath-six-gap-shared-seams-sharp-four-per-twenty-three.md#transfer-ledger) applies to the same continuation objective. The new guard is an exact neutral return at 7, not a period of an actual prime orbit. The separate run-by-run check below verifies 6,000 sampled eligible words.

```javascript
function graph(R){
 const v=[],idx=new Map(),edges=[];
 function put(a,b,D,H){const k=''+a+b+':'+H+':'+D.join('');let j=idx.get(k);if(j===undefined){j=v.length;idx.set(k,j);v.push({a,b,D,H})}return j}
 for(const a of [1,2])for(const b of [1,2]){
 let D=Array(16*R).fill(3);for(let j=0;j<16;j++)D[j*R]=0;put(a,b,D,0);
 }
 for(let h=0;h<v.length;h++){
  if(h>140000)throw Error('cap');
  const {a,b,D,H}=v[h], I=[3,3,3,3];edges[h]=[];
  for(let j=0;j<16;j++)for(let r=0;r<R;r++)I[j%4]=Math.min(I[j%4],D[j*R+r]);
  for(const c of [1,2])if(a!==b||b!==c){
   const d=(a+b+c)%3===2?1:-1,F=Array(16*R).fill(3),T=(H<<1)|(d===1?1:0);let sum=0;for(let k=0;k<6;k++)sum+=(k+1)*((T>>k)&1?1:-1);
   for(let j=0;j<16;j++){
    const x=1+(j>>2),y=1+(j%4),z=(2*y-x+2*d+10)%5;
    F[j*R]=I[j>>2]+1;
    if(z)for(let r=0;r<R-1;r++)if(r!==5||sum%7===0)F[((y-1)*4+z-1)*R+r+1]=D[j*R+r];
   }
   const w=Math.min(...F);
   for(let j=0;j<16;j++){
    let best=3;
    for(let r=0;r<R;r++){
     const k=j*R+r,f=F[k]-w;
     if(F[k]===3||f>=best) F[k]=3;
     else {F[k]=f;best=f;}
    }
   }
   edges[h].push([put(b,c,F,T&31),w,c]);
  }
 }
 return {v,edges};
}function certify(e,num,den){
 let P=Array(e.length).fill(0),max=0;
 for(let t=0;t<e.length;t++){
  let diff=false;
  for(let i=0;i<e.length;i++)for(const [j,w] of e[i]){
   const x=P[i]+den*w-num;
   if(P[j]<x){P[j]=x;max=Math.max(max,x);diff=true;}
  }
  if(!diff)return {max,t,P}
 }
 return null;
}function sequence(e){
 let A=Array(e.length).fill(-1e6);A.fill(0,0,4);
 const tab=[],memo=new Map();
 for(let t=0;t<800;t++){
  let max=Math.max(...A);tab.push(max);
  const sig=A.map(x=>x<0?-999:x-max).join(',');
  if(memo.has(sig)){let i=memo.get(sig);return {tab,i,t,period:t-i,inc:max-tab[i]}}
  memo.set(sig,t);
  const B=Array(e.length).fill(-1e6);
  for(let i=0;i<e.length;i++)if(A[i]>=0)for(const [j,w] of e[i]) B[j]=Math.max(B[j],A[i]+w);A=B;
 }
 return {tab};
}
function brute(w){
 const m=w.length-1,D=Array.from({length:m+1},()=>Array(5).fill(Infinity));D[0].fill(-1,1);
 for(let t=0;t<m;t++)for(let a=1;a<5;a++)if(D[t][a]<Infinity)for(let g=0;g<5;g++){
   let x=a,d=g;
   for(let l=1;l<=7&&t+l<=m;l++){
    x=(x+2*d+20)%5;if(!x)break;
    if(l!==7||Array.from({length:6},(_,j)=>(6-j)*((+w[t+j]+ +w[t+j+1]+ +w[t+j+2])%3===2?1:-1)).reduce((a,b)=>a+b,0)%7===0)D[t+l][x]=Math.min(D[t+l][x],D[t][a]+1);
    if(t+l<m)d+=(+w[t+l-1]+ +w[t+l]+ +w[t+l+1])%3===2?1:-1;
   }
 }
 return Math.min(...D[m]);
}
function checks(){
 let {edges}=graph(7),seed=371,words=0;
 function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>19}
 for(let i=0;i<6000;i++){
  let a=1+rnd()%2,b=1+rnd()%2,w=''+a+b,at=(a-1)*2+b-1,x=0,n=rnd()%140;
  for(let j=0;j<n;j++){let es=edges[at],move=es[rnd()%es.length];at=move[0];x+=move[1];w+=move[2];}
  if(x!==brute(w))throw Error('replay '+w); words++;
 }return words;
}
const {v,edges}=graph(7), s=sequence(edges);
if(v.length!==6174||s.i!==83||s.t!==135||s.inc!==9)throw Error('return');
if(s.tab.some((x,t)=>52*x>9*t)||s.tab[52]!==9||s.tab[104]!==18)throw Error('bound');
console.log(checks());
```
