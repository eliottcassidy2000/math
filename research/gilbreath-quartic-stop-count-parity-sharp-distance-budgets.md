# Exact parity-only stop-count budgets for the quartic switch

The [integer stop-count decoder](https://github.com/eliottcassidy2000/math/blob/13494f96cfa567ef765d3bf14afbd2e7c4b80eda/research/gilbreath-quartic-alias-two-count-palette-decoder.md) distinguishes all 81 legal maximal palettes. If each count reports only its **parity**, eight reads are necessary and sufficient even with feedback. The minimum fixed bank for distance d=2t+s+1 (t wrong parity bits and s located erasures), for d=1,…,15, is respectively
```
8, 10, 14, 16, 22, 24, 28, 32, 38, 40, 44, 48, 52, 56, 60.
```
In particular one erasure costs ten fixed parity reads and one lie costs fourteen, rather than four exact count reads for one error.

## Two independent halves

After subtracting the known empty-palette parity, the count increments are linear in the eight request bits. The exact phase scan gives 28 nonzero linear forms, split between bits {0,2,4,6} and {1,3,5,7}. Each support half contains all 14 nonzero four-bit forms except v₀=1111. Every form occurs at six or more distinct representatives. A half contains two independent ternary choices 00,01,10. Their differences fill F₂⁴, so each half must separately realize a dimension-four linear code of distance d. Even adaptively, with no faults, one can retain the larger surviving branch independently in each half, so each half needs at least four queries to distinguish its nine possibilities.

## Sharp fixed budgets

For a half, the [binary Griesmer bound](https://www.bitsavers.org/pdf/ibm/IBM_Journal_of_Research_and_Development/045/ibmrd0405M.pdf#page=1) gives the sum of ceil(d/2^i) for i=0,…,3. Also n≥2d, since any available form separates exactly four of the eight difference vectors that pair to 1 with v₀. At d=9 equality n=18 is impossible: on that affine hyperplane equality would force all eight weights to equal 9. Fourier independence on the hyperplane forces the multiplicities of v and v+v₀ to coincide (their restricted signs are opposite, and the seven nonconstant characters are independent). On the linear hyperplane x·v₀=0 these pairs contribute twice the same bit. Dividing by two would give a dimension-three binary code of length 9 and minimum distance at least 5; Griesmer requires 10. Thus d=9 needs n≥19.

The replay constructs banks meeting these bounds. Through d=7 choose distinct forms; for d≥8 use pairs v,v+v₀, except at d=9, where three forms added to the d=8 bank suffice. The replay checks all 15 nonzero differences and uses no form more than three times per half, hence distinct physical phases are available. This is a parity-only palette decoder, not a primality or chronology test.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const counts=Array.from({length:9},()=>new Uint16Array(Q));
for(let i=0;i<9;i++){
 let e=i?1<<(i-1):0;
 const C=counts[i], A=shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e);
 for(const [s] of A)for(const t of f)C[norm(s-t)]++;
}
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e&15));
const read=b=>E.map(e=>counts[0][b]+counts.slice(1).reduce((v,c,i)=>v+((e>>i)&1)*(c[b]-counts[0][b]),0));

const groups=[new Map(),new Map()];
for(let b=0;b<2145;b++){
 const x=counts.slice(1).reduce((w,c,i)=>w|(((c[b]-counts[0][b])&1)<<i),0);
 if(!x)continue;
 if((x&85)&&(x&170))throw Error("mixed phase");
 const side=(x&85)?0:1;
 let q=0;for(let i=0;i<4;i++)q|=((x>>(2*i+side))&1)<<i;
 const M=groups[side];
 if(!M.has(q))M.set(q,[]);M.get(q).push(b);
}
for(const G of groups)if(G.size!==14||G.has(15))throw Error("bad forms");
const pop=x=>{let w=0;for(;x;x&=x-1)w^=1;return w;};
const rowDist=A=>Math.min(...Array.from({length:15},(_,i)=>A.reduce((w,r)=>w+pop((i+1)&r),0)));
const V=Array.from({length:14},(_,i)=>i+1);
const bank=[null];
for(let d=1;d<=7;d++){
 let n=[1,2,4,8].reduce((a,x)=>a+Math.ceil(d/x),0),out=null;
 function dfs(i,A){
  if(A.length===n){if(rowDist(A)>=d){out=A;return true;}return false;}
  for(let j=i;j<=14-(n-A.length);j++)if(dfs(j+1,[...A,V[j]]))return true;
  return false;
 }
 if(!dfs(0,[]))throw Error("Griesmer "+d);bank[d]=out;
}
for(let d=8;d<=15;d++){
 if(d===9){
  for(let a=1;a<15&&!bank[d];a++)for(let b=a+1;b<15&&!bank[d];b++)for(let c=b+1;c<15&&!bank[d];c++){
   const A=[...bank[8],a,b,c];if(rowDist(A)>=d)bank[d]=A;
  }
 }else{
  function f(i,left,A){if(i===8){return !left&&rowDist(A)>=d?A:null;}
    for(let c=0;c<=left;c++){const B=f(i+1,left-c,A.concat(Array(c).fill([i,15^i]).flat()));if(B)return B;}return null;}
  bank[d]=f(1,d,[]);
 }
 if(!bank[d])throw Error("two-doubling construction "+d);
}
console.log(bank.slice(1).map(a=>[a.length,rowDist(a),Math.max(...V.map(v=>a.filter(x=>x===v).length))]));

const target=[4,5,7,8,11,12,14,16,19,20,22,24,26,28,30];
for(let d=1;d<=15;d++){
 if(bank[d].length!==target[d-1]||rowDist(bank[d])!==d)throw Error(d);
 for(const M of groups){const ct=new Map();for(const v of bank[d]){
  const j=ct.get(v)??0;if(M.get(v)[j]===undefined)throw Error("too few phases");ct.set(v,j+1);
 }}
}

```
