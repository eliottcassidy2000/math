# Minimum adaptive probe budgets for the 24 Pollock packet charts

The inputs are the [binary membership words and fixed-bank results](https://github.com/eliottcassidy2000/math/blob/829b8aa120f945c2fc6b417a1d78ea6b1bc20542/05-knowledge/results/euclid_pollock_first_digit_packet_readout_code_20261212.md). A query asks whether one mark belongs to the chosen chart. No query may be repeated along any path; different paths may use different marks. The decoder must handle adversarial flips and flagged erasures up to the budget.

```
wrong replies, flagged erasures    fixed bank   adaptive
0,0                                    7           5
0,1                                   10           6
1,0                                   15           8
1,1                                   18          10
```

Twenty-four chart identities require five ordinary binary bits. Erasing the first probe gives the six-query lower bound for one flag. At most one lie gives the ordinary sphere bound 24(H+1)≤2^H even adaptively, since for each possible chart the no-lie transcript and each of H single-lie transcripts are distinct and disjoint from all other chart possibilities. Pad shorter leaves by unused queries for that argument. This excludes H=7. For both resources the first-erasure version gives H≥9, and exact decision-tree exhaustion excludes H=9 with distinct probes.

The state is four disjoint candidate sets according to which resources (lie, erasure) have been used. An honest response keeps each class intersected with that response; a first lie moves the nonmatching class to lie-spent; a flagged erasure moves all erasure-unused possibilities to erasure-spent without filtering membership. The exact recursion tries all unused coordinates and requires all feasible branches to win. The only pruning uses binary sphere lower bounds: consider no further erasures or force a flag now. On success, the code explicitly walks all branches of the recovered policy, checking uniqueness at the horizon and no repeated coordinate.

```js
const sets=[3,4,5,6,7,8,27,28,29,33,34,35,54,55,56,57,58,59];
const codes=[8143,40952,65081,258169,258631,230351,32143,237040,60983,221689,228934,230334,173687,91101,212810,105150,62891,253137,117367,156651,220876,169790,63901,245089];
const Q=sets.map((_,i)=>codes.reduce((m,c,j)=>m|(((c>>i)&1)<<j),0));
const full=(1<<24)-1;
const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z};
function solve(H,L,E){
 const bad=new Set(),good=new Map();let calls=0,checked=0;
 function weight([a,b,c,d],t){return Math.max((pc(a)+pc(c))*(L?t+1:1)+pc(b)+pc(d), E?2*(pc(a)*(L?t:1)+pc(b)):0)}
 function branches([a,b,c,d],m){const a1=a&m,a0=a^a1,b1=b&m,b0=b^b1,c1=c&m,c0=c^c1,d1=d&m,d0=d^d1;const x=[[a0,b0|(L?a1:0),c0,d0|(L?c1:0)],[a1,b1|(L?a0:0),c1,d1|(L?c0:0)]];if(E)x.push([0,0,a,b]);return x;}
 function D(A,t,R){if(pc(A.reduce((a,b)=>a|b,0))<=1)return true;if(!t||weight(A,t)>2**t)return false;const k=[...A,t,R].join(',');if(bad.has(k))return false;if(good.has(k))return true;calls++;
 const opts=[];for(let i=0;i<18;i++)if(R>>i&1){const B=branches(A,Q[i]).sort((a,b)=>weight(b,t-1)-weight(a,t-1));if(weight(B[0],t-1)<=2**(t-1))opts.push([i,B]);}
 opts.sort((a,b)=>weight(a[1][0],t-1)-weight(b[1][0],t-1));for(const [i,B] of opts)if(B.every(x=>D(x,t-1,R^(1<<i)))){good.set(k,i);return true}bad.add(k);return false;}
 function verify(A,t,R){if(pc(A.reduce((a,b)=>a|b,0))<=1)return;if(!t)throw Error("depth");const k=[...A,t,R].join(","),i=good.get(k);if(i===undefined||!(R>>i&1))throw Error("missing or reused probe");checked++;for(const x of branches(A,Q[i]))verify(x,t-1,R^(1<<i));}
 const I=[full,0,0,0],R=(1<<18)-1,ok=D(I,H,R);if(ok)verify(I,H,R);return {ok,H,L,E,calls,checked,first:sets[good.get([...I,H,R].join(","))]};
}
const cases=[[5,0,0],[6,0,1],[8,1,0],[9,1,1],[10,1,1]];
const results=cases.map(a=>solve(...a));
if(results.map(x=>Number(x.ok)).join("")!=="11101")throw Error("budget mismatch");
console.log(results);
```

The 10-probe winning policy has 1,392 visited internal nodes under path replay and starts at mark 4. These are identification budgets for the first-digit packet code only, not deeper lifting or a change to the original two-read interpolation problem.
