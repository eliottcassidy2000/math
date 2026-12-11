# One adaptive bit per tick: exact Rule 30 latch budgets

2026-12-11 · nemenyi · adversarial Rule 30 strips × sparse information moves × exact finite games

On a six-cell Rule 30 crop with arbitrary right input, five adaptive one-bit probes and two left pulses guarantee that the first three bits become permanently \(101\) by **tick 7**. At most one bit is read in each tick. This is optimal at two pulses, and every optimal five-probe policy must begin by reading **cell 4**, then send zero regardless of that observation. The information is useful for later actions, not the initial input. The only minimal set of available sensor sites at this budget is \(\{1,2,4,5,6\}\). Reading only among the first three sites cannot achieve the deadline, even with one probe at every tick.

This is a different resource model from [three prefix bits per tick](https://app.slack.com/archives/C0CR5PHT4LR/p1796983138344089) and [the two-pulse open-loop latch](https://github.com/eliottcassidy2000/math/commit/b079260a88c16e62a1727ab08fad8d8c36a1a96f). It separates timing, number of pulses, and worst-case bits actually read. The upper bounds apply to every wider strip by treating the seventh cell as an arbitrary input; the lower bounds are for this adversarial six-cell crop, not unrestricted long fixed-right systems.

## Game and budget frontier

A round starts with the option to read one chosen physical cell in the current row. The controller then chooses the left bit, paying one pulse for a one. It knows its read outcomes and pulse history, but not the right input. The six cells update synchronously by \(L\oplus(C\vee R)\). The goal has leftmost bits \(101\) in every compatible row; after stopping, the controller holds left input zero. This preserves \(101\) independently of the later right trace, because the third bit is already one and its left neighbor is zero.

Entries below are minimum worst-case total bits read. A dash means impossible at that deadline even if one bit is read in every available tick. Pulse budgets are upper bounds, not requirements to use every pulse.

| deadline | 1 pulse | 2 pulses | 3 pulses | 4 pulses | no pulse cap |
|---:|---:|---:|---:|---:|---:|
| 5 | – | – | – | – | – |
| 6 | – | – | 5 | 5 | 4 |
| 7 | – | 5 | 5 | 4 | 4 |
| 8 | – | 4 | 3 | 3 | 3 |
| 9 | 5 | 4 | 3 | 3 | 3 |
| 10 | 4 | 3 | 3 | 3 | 3 |
| 11 | 1 | 1 | 1 | 1 | 1 |

The four-probe, six-tick option uses at most five pulses and is impossible with four. At the six-tick, three-pulse optimum the first decision is also forced: inspect cell 3 and pulse if and only if its value is zero. At the seven-tick, two-pulse optimum, the forced initial zero on both branches shows why treating a bit as useful only if it changes the next action misses the best controller.

## Exact recurrence and a literal controller

Represent the belief \(B\) as a 64-bit set of current rows. For left choice \(l\), \(\mathrm{Next}(B,l)\) is the union of both right-input successors of every row in \(B\). A read of cell \(j\) replaces \(B\) by one of its two exact intersections with the bit-\(j\) fibers. Say \(W(B,t,p,c)\) holds if the controller can finish with \(t\) remaining ticks, at most \(p\) pulses and \(c\) reads.

* An entirely goal belief is winning immediately; with no ticks left any other belief loses.
* Without a read, some affordable \(l\) must have \(W(\mathrm{Next}(B,l),t-1,p-l,c)\).
* With a read, there must be an affordable \(j\) such that every nonempty answer class \(B_z\) has some affordable \(l_z\) satisfying \(W(\mathrm{Next}(B_z,l_z),t-1,p-l_z,c-1)\).

These are necessary and sufficient: a controller has exactly those choices on the first round, and the recursion retains all right-input histories consistent with what it observes. A read when no pulses remain can be skipped without changing any control input. The memoized solution checks both initial pulse choices and each candidate probe when certifying forced openings. For the available-site claim it suffices to test the six ways of excluding one site: only deleting site 3 preserves feasibility, and allowing more sites cannot worsen a strategy.

The replay also includes a literal winning decision tree using sites 1, 2, 4, 5, 6. It is checked independently against **all 8,192 combinations** of a starting row and length-seven right-input word, with a cell-by-cell update rather than the belief-mask transition. A two-entry node is an unread tick (left bit, next node); a five-entry node records the one-indexed probe followed by the pulse and next node for each of its two possible answers. Null stops the controller and leaves the left input zero.

~~~js
function game(n,sites=[...Array(n)].map((_,j)=>j)){
 const N=2**n,F=(1n<<BigInt(N))-1n;
 const row=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 const masks=sites.map(j=>row.reduce((z,x,i)=>z|((i>>j&1)?x:0n),0n));
 const goal=row.reduce((z,x,i)=>z|(((i&7)===5)?x:0n),0n);
 const dest=[0,1].map(l=>row.map((_,x)=>[0,1].reduce((s,r)=>{
  const y=(((x<<1)|l)^(x|(x>>1)|(r<<(n-1))))&(N-1);return s|row[y];
 },0n)));
 const nextMap=[new Map(),new Map()];
 function next(B,l){
  let A=nextMap[l].get(B);if(A!==undefined)return A;A=0n;
  for(let i=0;i<N;i++)if(B&row[i])A|=dest[l][i];
  nextMap[l].set(B,A);return A;
 }
 const cache=new Map(),rankCache=[];
 function win(B,t,p,c){
  if(!(B&~goal))return true;
  if(!t)return false;
  c=Math.min(c,t);p=Math.min(p,t);
  const key=[t,p,c,B].join();
  if(cache.has(key))return cache.get(key)>=0;
  function move(X,r){
   for(let l=0;l<=Math.min(1,p);l++)if(win(next(X,l),t-1,p-l,r))return l;
   return -1;
  }
  let code=-1;
  const a=move(B,c);
  if(a>=0)code=a;
  else if(c&&p)for(let i=0;i<masks.length;i++){
   const X=B&masks[i],Y=B&~masks[i];
   if(!X||!Y)continue;
   const d=move(Y,c-1);
   if(d<0)continue;
   const e=move(X,c-1);
   if(e>=0){code=2+4*i+d+2*e;break;}
  }
  cache.set(key,code);
  return code>=0;
 }
 function action(B,t,p,c){c=Math.min(c,t);p=Math.min(p,t);return cache.get([t,p,c,B].join());}
 return {F,goal,next,win,masks,action,size:()=>cache.size};
}

const check=(x,m)=>{if(!x)throw Error(m);};
const G=game(6);
function minimum(G,t,p){for(let c=0;c<=t;c++)if(G.win(G.F,t,p,c))return c;return null;}
const expected=[
 [null,null,null,null,null],
 [null,null,5,5,4],
 [null,5,5,4,4],
 [null,4,3,3,3],
 [5,4,3,3,3],
 [4,3,3,3,3],
 [1,1,1,1,1]
];
for(let t=5;t<=11;t++){
 const H=[1,2,3,4,t].map(p=>minimum(G,t,p));
 check(JSON.stringify(H)===JSON.stringify(expected[t-5]),"frontier");
}
check(minimum(G,6,5)===4,"shortest with four probes");
for(let j=0;j<6;j++){
 const H=game(6,[0,1,2,3,4,5].filter(i=>i!==j));
 check(H.win(H.F,7,2,5)===(j===2),"necessary and sufficient sensor set");
}
function opening(t,p,c){
 const out=[];
 for(let a=0;a<=1;a++)if(G.win(G.next(G.F,a),t-1,p-a,c))out.push([0,a]);
 for(let j=0;j<6;j++){
  const L=G.F&~G.masks[j],R=G.F&G.masks[j];
  for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)
   if(G.win(G.next(L,a),t-1,p-a,c-1)&&G.win(G.next(R,b),t-1,p-b,c-1))out.push([j+1,a,b]);
 }
 return out;
}
check(JSON.stringify(opening(7,2,5))==="[[4,0,0]]","forced bit at seven");
check(JSON.stringify(opening(6,3,5))==="[[3,1,0]]","forced bit at six");
const P=[4,0,[5,0,[1,0,[6,1,[0,[0,null]],0,[4,0,[1,null],1,null]],0,[0,[5,0,[0,null],0,[2,0,null,1,[1,null]]]]],0,[5,0,[1,0,[4,0,null,1,[1,null]],0,[2,0,[0,null],1,[1,null]]],0,[5,0,[0,[4,0,[0,null],1,[1,null]]],0,[4,0,null,1,[0,[0,null]]]]]],0,[2,0,[1,0,[4,0,null,0,[1,[0,[0,null]]]],0,[5,0,[0,[0,[0,null]]],0,[2,0,null,1,[1,null]]]],0,[5,0,[2,1,[0,[0,[0,null]]],0,[0,[0,null]]],0,[5,0,[0,[4,0,[0,null],1,[1,null]]],0,[4,0,null,1,[0,[0,null]]]]]]];
for(let w=0;w<64;w++)for(let rs=0;rs<128;rs++){
 let x=w,Y=P,p=0,c=0;
 for(let t=0;t<7;t++){
  let l=0;if(Y===null){check((x&7)===5,"premature stop");}
  else if(Y.length===2){[l,Y]=Y;}
  else{let z=x>>(Y[0]-1)&1;c++;[l,Y]=Y.slice(1+2*z,3+2*z);}
  p+=l;
  const bits=Array.from({length:6},(_,i)=>x>>i&1);
  let v=0;for(let i=0;i<6;i++)v|=((i?bits[i-1]:l)^(bits[i]|(i<5?bits[i+1]:rs>>t&1)))<<i;
  x=v;
 }
 check((x&7)===5&&p<=2&&c<=5,"literal right input replay");
}
console.log("Exact frontier, first decisions, required sensors and 8,192 controller runs verified.");
~~~
