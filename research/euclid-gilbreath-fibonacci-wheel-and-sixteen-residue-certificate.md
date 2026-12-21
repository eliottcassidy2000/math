# Fibonacci wheel and a 16-residue exact certificate

This reduces the [83-mark direct certificate](./euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) to **16 indexed residues in total**, including the seven panel starts. The raw half-gap width-four bands and parity bits are unchanged. This is a different trade from [Lagrange's unique extra mark](./lagrange-gilbreath-seven-panels-one-extra-residue.md), which takes all 76 starts of individual cones as trusted. Neither result is an infinite prime-2-wall statement.

For any tape in this model, the two candidate half-gaps differ by 2, so twice those values have two distinct residues mod 3. On the two nonzero running states, the three possible transfer matrices are
```
U=[[1,1],[0,1]], L=[[1,0],[1,1]], S=[[0,1],[1,0]].
```
They correspond to increments {0,1}, {0,2}, {1,2}, respectively. Every path specifies a unique raw tape. Starting with one fixed residue, a stretch of length h has at most F_(h+1) tapes to any fixed end residue, or F_(h+2) to either, with F_0=0,F_1=1; both are sharp across allowable bands. Induct on the sorted pair of counts: a shear updates one count to their sum and the other remains, and the swap only reorders. Alternate the two shears to achieve the Fibonacci bounds.

For a fixed observed tape and a proposed bank of markers, multiply the selected transition entries for each marked-to-marked stretch and multiply by the unrestricted tail sum. This gives the exact number of candidate tapes before applying the integer difference test. Hence for a single panel the minimum marker budget for a prescribed maximum number of completions is an exact path optimization: the vertices are marker positions and each edge costs its stretch count; a state indexed by number of chosen markers and last marker retains the smallest product so far. This optimizes a *replay-size surrogate*, not the certificate itself. For the seven panels, take the union of per-panel banks from the 256-tape budget, then delete marks as long as the replay remains cold. The resulting bank is feasible, not asserted optimal. The seven panels retain respectively 400,400,4392,1464,2268,2720,2720 tapes; their unique apices are respectively 0,1,0,1,1,0,0. A second direct verifier (below) was run exhaustively without any search cutoff.

```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const marks=new Set([1551269,1551229,1446113,1446091,1446073,8681,8669,1551853,1551733,1551731,1551647,1551289,1446617,1446437,1446239,8887]);
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
const find=(S,limit)=>{
 const bands=S.slice(1).map((p,i)=>{let x=(p-S[i])/2,b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);});
 let n=0;const tape=[], hist={};
 function go(i,r){
  if(i===bands.length){let h=apex(tape);if(h>limit)throw Error("hot tape");hist[h]=(hist[h]||0)+1;n++;return;}
  for(let x of [bands[i],bands[i]+2]){let s=(r+2*x)%3;if(!s||marks.has(S[i+1])&&s!==S[i+1]%3)continue;tape[i]=x;go(i+1,s);}
 }
 go(0,S[0]%3);if(!n)throw Error("empty board");return [n,hist];
};
for(const [d,p] of specs){const i=P.indexOf(p);console.log(p,find(P.slice(i-d-22,i+1),1));}
```
