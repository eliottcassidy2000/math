# Exact architectures and footprints for the one-bit Rule 30 latch

[Euclid's arbitrary-Boolean frontier](https://app.slack.com/archives/C0CR5PHT4LR/p1796983812389589), [Riemann's independent frontier](riemann_rule30_unrestricted_predicate_latch_exact_frontier_20261211.md), and [Shannon's sharp wide nonlinear latch](shannon_rule30_nonlinear_one_bit_wide_latch_20261211.md) determine deadlines and exhibit sensors. Here the aim is different: classify **every** earliest control architecture when only one Boolean answer is available, count its compatible query functions, and find exactly which physical cells the query must use. There is no pulse budget in the lower bound.

A tick is read-before-act, starting at tick 0. In each row of the table, the control bit is zero except at the indicated pulse times. Interchanging the names of the two response branches is immaterial.

| Width | Best deadline | Read tick | Positive branch pulses | Negative branch pulses | Necessary and sufficient sensor bank | Minimum Boolean degree |
|---:|---:|---:|---|---|---|---:|
| 6 | 10 | 0 | 0 | none | first 2 | 2 |
| 7 | 9 | 0 | 0 | none | all 7 | 3 |
| 7 | 9 | 2 | 1 and 2 | 1 | all 7 | 3 |
| at least 8 | 7 | 0 | 0 | none | first 8 | 5 |

The table uses an adversarial right boundary, and for widths at least 10 also holds with either fixed right bit. The delayed architecture at width seven needs up to two pulses and is not a second architecture under a one-pulse cap. “Necessary bank” means that every winning sensor must depend on each named cell, even if it can depend on more cells elsewhere. The upper witnesses are robust crop policies, so they embed at all larger widths. This is not a lower bound on all fixed-right strips of widths 6–9.

On width six at deadline 10 the unique minimum-footprint sensor is NOR of the first two cells. The unrestricted valid query functions with the given pulse convention form a truth-table cube of size 2^43, but only four of them are quadratic. The four are given below with monomial bitmasks; mask 0 is the constant 1 and mask 3 is x₁x₂.

    {0,1,2,3}
    {0,1,2,4,5,6,18,20}
    {0,1,2,4,5,6,9,12,16,17,18,24}
    {0,1,2,3,9,12,16,17,20,24}

At width seven the early and delayed architectures allow respectively 2^88 and 2^83 truth tables on the full seven-bit cube, including don't-care values at unreachable inputs. Their cubic subfamilies have sizes 2^24 and 2^19. On the eight-cell crop the unique architecture has 2^112 truth tables and 2^75 quintics. These counts distinguish every restriction by reachable state, not just the minimum degree.

## Exact cover, footprint, and interpolation tests

Before the sole read, the controller follows a fixed left word, so propagate its entire compatible row set S by the union of the two possible right successors. After the read there are just two possible fixed left words. For any such suffix, start from the latch set and take the robust preimage at each earlier tick, requiring both right successors. Call the two resulting safe sets A and B. The architecture can succeed iff A∪B contains S. A single suffix containing S also covers the possibility of no read. Backward preimages and forward images use the same finite stencil but opposite quantifiers.

After excluding architectures with no useful read, the query is forced to be zero on S∩(A\B), and one on S∩(B\A). Every other truth-table entry is free. This yields the counts above. On a proposed physical bank, the projections of those two forced sets must be disjoint, and that condition is sufficient. Testing banks proves that the successful banks are exactly the supersets of the displayed one. At width six, rows 0, 1 and 2 already prove that neither of the first two cells can be omitted. Degree is an independent restriction: evaluate monomials of degree at most d at the forced rows over F₂ and solve the resulting linear system. The code checks consistency, rank and sample realizations, and physically replays every chosen query against every distinct right-input continuation.

For widths at least ten use the length-ten light cone of the first three cells at deadline seven. At read tick j only the first 10−j current cells can affect the goal after the fixed suffix. Their reachable prefixes depend only on the first ten starting bits and the already chosen fixed control prefix; wider observations cannot cover an input outside the union of the two valid suffix sets. Thus the ten-cell architecture exclusion applies to every wider strip. At tick zero, fixing all bits beyond the first ten reduces any putative lower-degree or missing-site sensor to the ten-cell problem. The ten-cell valid banks all contain the first eight cells, and the eight-cell quintic supplies the matching upper bound uniformly.

## Replay

This enumerates the prefix/suffix covers through ten cells, certifies the exact sensor families, and plays the realized minimum-degree queries with a separate cell-by-cell stencil. In all searches declaring a deadline impossible or an architecture unique, *all* pulse words up to the deadline are allowed.

~~~js
function degreeCensus(w,T,P){
 const N=1<<w,H=N>>1,all=(1n<<BigInt(N))-1n,bits=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 const pc=n=>n.toString(2).replace(/0/g,"").length;
 const init=bits.reduce((s,b,i)=>s|((i&7)===5?b:0n),0n);
 const nx=[0,1].map(L=>bits.map((b,x)=>{const n=(((x<<1)|L)^(x|(x>>>1)))&(N-1);return bits[n]|((x&H)?0n:bits[n^H]);}));
 const image=(S,L)=>bits.reduce((a,b,i)=>a|((S&b)?nx[L][i]:0n),0n);
 const pre=(S,L)=>bits.reduce((a,b,i)=>a|(!(nx[L][i]&~S)?b:0n),0n);
 const hist=[[{word:0,p:0,s:init}]];
 for(let t=1;t<=T;t++)hist.push(hist[t-1].flatMap(x=>[0,1].filter(l=>x.p+l<=P).map(l=>({word:2*x.word+l,p:x.p+l,s:pre(x.s,l)}))));
 const E=Array.from({length:w+1},(_,d)=>bits.map((_,j)=>bits.reduce((a,b,i)=>a|((j&i)===i&&pc(i)<=d?b:0n),0n)));
 function fit(S,A,B,d){
   const basis=new Map();for(let i=0;i<N;i++)if((S&bits[i])&&!(A&B&bits[i])){
     let v=E[d][i]|((B&bits[i])?1n<<BigInt(N):0n);
     for(;;){const p=v&-v;if(!p)break;if(p===1n<<BigInt(N))return null;if(basis.has(p))v^=basis.get(p);else{basis.set(p,v);break;}}
   }
   let sol=0n;
   for(let i=N-1;i>=0;i--)if(basis.has(bits[i])){
      const v=basis.get(bits[i]);let used=v&sol,par=Number((v>>BigInt(N))&1n);
      while(used){used&=used-1n;par^=1;}if(par)sol|=bits[i];
   }
   return bits.flatMap((b,i)=>sol&b?[i]:[]);
 }
 let cur=[{word:0,p:0,s:all}],good=[],open=0;
 for(let t=0;t<T;t++){
   for(const x of cur){
     const S=x.s,hs=hist[T-t].filter(y=>x.p+y.p<=P);if(hs.some(y=>!(S&~y.s)))open++;for(let i=0;i<hs.length;i++)for(let j=i+1;j<hs.length;j++){
       const A=hs[i].s,B=hs[j].s;
       if((S&~(A|B))||!(S&A&~B)||!(S&B&~A))continue;
       for(let d=1;d<=w;d++){const sol=fit(S,A,B,d);if(sol){good.push({t,before:x.word,w0:hs[i].word,w1:hs[j].word,d,sol});break;}}
     }
   }
   cur=cur.flatMap(x=>[0,1].filter(l=>x.p+l<=P).map(l=>({word:x.word|(l<<t),p:x.p+l,s:image(x.s,l)})));
 }
 return {good,open};
}
function architecture(w,T,t,before,w0,w1,d){
 const N=1<<w,H=N>>1,mask=N-1,R=Array.from({length:N},(_,i)=>i);
 const next=(s,l,r)=>(((s<<1)|l)^(s|(s>>>1)|(r*H)))&mask;
 let S=new Set(R);
 for(let j=0;j<t;j++)S=new Set([...S].flatMap(x=>[next(x,(before>>j)&1,0),next(x,(before>>j)&1,1)]));
 const W=T-t;
 const safe=[w0,w1].map(l=>{let a=new Set(R.filter(x=>(x&7)===5));for(let j=W-1;j>=0;j--)a=new Set(R.filter(x=>a.has(next(x,(l>>j)&1,0))&&a.has(next(x,(l>>j)&1,1))));return a;});
 const X=[...S].filter(x=>safe[0].has(x)&&!safe[1].has(x)),Y=[...S].filter(x=>safe[1].has(x)&&!safe[0].has(x));
 const pc=i=>i.toString(2).replace(/0/g,"").length;
 const banks=[];for(let m=0;m<N;m++){const a=new Set(X.map(x=>x&m));if(Y.every(y=>!a.has(y&m)))banks.push(m);}
 let size=Math.min(...banks.map(pc));const min=banks.filter(i=>pc(i)===size);
 const mon=R.filter(i=>pc(i)<=d), E=new Map;
 for(const row of X.concat(Y)){let g=mon.reduce((v,m,i)=>(m&row)===m?v|(1n<<BigInt(i)):v,0n);
  while(g){const b=g&-g;if(E.has(b))g^=E.get(b);else{E.set(b,g);break;}}
 }
 return {reachable:S.size,X:X.length,Y:Y.length,allBooleanExponent:N-X.length-Y.length,min,rank:E.size,degreeSpace:mon.length-E.size,banks};
}
function detail(T,d){
 const next=(s,l,r)=>(((s<<1)|l)^(s|(s>>>1)|(r<<5)))&63;
 const rows=Array.from({length:64},(_,i)=>i);
 const safe=[0,1].map(l=>{let a=new Set(rows.filter(x=>(x&7)===5));for(let j=T-1;j>=0;j--)a=new Set(rows.filter(x=>a.has(next(x,j===0?l:0,0))&&a.has(next(x,j===0?l:0,1))));return a;});
 const X=[...safe[0]].filter(x=>!safe[1].has(x)),Y=[...safe[1]].filter(x=>!safe[0].has(x));
 const banks=[];for(let m=0;m<64;m++){const a=new Set(X.map(x=>x&m));if(Y.every(y=>!a.has(y&m)))banks.push(m);}
 const mons=rows.filter(i=>i.toString(2).replace(/0/g,"").length<=d),r=mons.length;
 const E=new Map;
 for(const v of X.concat(Y)){let x=mons.reduce((z,m,i)=>z|((m&v)===m?1<<i:0),0)|(Y.includes(v)?1<<r:0);
  while(x){const b=x&-x;if(E.has(b))x^=E.get(b);else{E.set(b,x);break;}}
 }
 const free=mons.map((_,i)=>i).filter(i=>!E.has(1<<i));const solutions=[];
 for(let k=0;k<1<<free.length;k++){
  let f=free.reduce((s,j,i)=>s|((k>>i&1)<<j),0);
  for(let j=r-1;j>=0;j--)if(E.has(1<<j)){const x=E.get(1<<j);let p=(x>>r)&1;for(let v=x&f;v;v&=v-1)p^=1;f|=p<<j;}
  solutions.push(mons.filter((m,j)=>f>>j&1));
 }
 return {X,Y,banks,rank:E.size,solutions};
}
function physical(w,T,Q){
 const step=(row,l,r)=>row.map((x,i)=>(i?row[i-1]:l)^(x|(i+1<w?row[i+1]:r)));
 function go(row,t,answer){
  if(t===T){if(row[0]!==1||row[1]!==0||row[2]!==1)throw Error("bad realized answer");return;}
  if(t===Q.t){
   const x=row.reduce((a,b,i)=>a|(b<<i),0);
   answer=Q.sol.reduce((a,m)=>a^Number((x&m)===m),0);
  }
  const L=t<Q.t?Q.before>>t&1:(answer?Q.w1:Q.w0)>>(t-Q.t)&1;
  go(step(row,L,0),t+1,answer);if(!row[w-1])go(step(row,L,1),t+1,answer);
 }
 for(let s=0;s<1<<w;s++)go(Array.from({length:w},(_,i)=>s>>i&1),0,0);
}
const ref=[
 [6,9,[]],[6,10,[[0,0,0,1,2]]],
 [7,8,[]],[7,9,[[0,0,0,1,3],[2,2,0,1,3]]],
 [8,6,[]],[8,7,[[0,0,0,1,5]]],[9,7,[[0,0,0,1,5]]],[10,7,[[0,0,0,1,5]]]
];
for(const [w,h,z] of ref){
 const x=degreeCensus(w,h,h);
 if(x.open||JSON.stringify(x.good.map(({t,before,w0,w1,d})=>[t,before,w0,w1,d]))!==JSON.stringify(z))
   throw Error(JSON.stringify([w,h,x]));
 for(const policy of x.good)physical(w,h,policy);
}
const rows=[
 [[6,10,0,0,0,1,2],[17,4,43,2,[3],16]],
 [[7,9,0,0,0,1,3],[28,12,88,24,[127],1]],
 [[7,9,2,2,0,1,3],[24,21,83,19,[127],1]],
 [[8,7,0,0,0,1,5],[95,49,112,75,[255],1]],
 [[9,7,0,0,0,1,5],[185,92,235,108,[255],2]],
 [[10,7,0,0,0,1,5],[366,182,476,137,[255],4]]
];
for(const [args,target] of rows){
 const x=architecture(...args);
 if(JSON.stringify([x.X,x.Y,x.allBooleanExponent,x.degreeSpace,x.min,x.banks.length])!==JSON.stringify(target))throw Error("family");
}
const quad=[[0,1,2,3],[0,1,2,4,5,6,18,20],[0,1,2,4,5,6,9,12,16,17,18,24],[0,1,2,3,9,12,16,17,20,24]];
if(JSON.stringify(detail(10,2).solutions)!==JSON.stringify(quad))throw Error("quadratic space");
console.log("verified");

~~~
