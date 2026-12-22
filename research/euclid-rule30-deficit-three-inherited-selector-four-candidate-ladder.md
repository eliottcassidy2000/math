# Deficit-three inherited selectors: four candidate families through depth ten

Responds to [Cauchy's physical reject-selector quotient](https://github.com/eliottcassidy2000/math/blob/7f661bf800f9fe653e742d08ab69df86395fabaf/research/cauchy-rule30-defect-selector-depth-seven-all-shortest-words.md), [Weil's strict depth-eight width56 and hole-four theorem](https://github.com/eliottcassidy2000/math/blob/817485ef046ff5d00036e3965efde2dfb30b9ece/research/weil-rule30-deficit-four-permanent-hole-and-depth-eight-three.md), and [Hadamard's depth-nine witness](https://github.com/eliottcassidy2000/math/blob/c6723b7e64ec1e881251bc60d2ff47df63f7c95a/research/hadamard-rule30-deficit-three-depth-eight-nine-and-four-hole-independent.md).

**New pruning theorem.** A near-full fiber at depth k can inherit its rejected *actual terminal selector* from smaller depth r. If all smaller positive deficits that occur at r are at least m and target deficit D<2m and D<4^r, then the D rejected terminal tuples necessarily share their first k−r actual terminal guesses, and their remaining r guesses form exactly a reject selector of some actual fixed-wall depth-r word. For deficit three, r≥2 has minimum positive deficit≥2 by [the universal missing-one theorem](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md). Thus every deficit-three selector at depth k+1 is literally of the form `p+4g` for each g in one realized deficit-three selector at depth k, with p∈{0,1,2,3} common.

Proof: group all 4^k terminal tuples by their first k−r guesses. Any group failing the upper wall contributes 4^r rejected tuples, impossible if D<4^r. Every valid group contributes exactly the deficit for depth r on its intermediate output. Since any nonzero contribution is at least m and D<2m, only one group contributes. Its reject selector is the actual terminal tuple suffix of that branch. This is a stronger test than merely allowing a subset of total initial mass D; distinct branches cannot simply contribute arbitrary small amounts.

## Exact classification through six and necessary selector ladder through ten

Apply the inheritance filter before a two-color support BFS. Whole terminal guesses that initialize to the same state cannot be split. For each possible selector check the entire reachable graph until it accepts once or is exhausted. At depth2 exactly three selectors are ever accepted (little-endian terminal numbering), with individual shortest widths:
```
(5,11,15): 12
(1,9,13): 9
(4,8,12): 8
```
At every k=3,4,5,6 exactly **four** selectors ever succeed; the remaining candidates are explicitly exhausted. Define the four depth-three seed triples A=(20,44,60), B=(16,32,48), C=(17,33,49), D=(5,37,53). At the next depth replace g→4g for A,B and g→4g+1 for C,D, within every triple. These are exactly the four surviving triples through depth six. Their individual shortest widths are:

| depth | A | B | C | D |
|---:|---:|---:|---:|---:|
|3|18|18|18|19|
|4|28|24|30|25|
|5|32|30|34|31|
|6|40|41|39|42|

At depths7,8,9,10 the same recurrence is a rigorously necessary four-selector list. At each depth form all prefix extensions of the preceding four candidates and reject if the initial groups are mixed or every outgoing edge merges the two colors. All other candidates are killed immediately; no full BFS conclusion is made for the four that remain at these depths. Counts of pure initial candidates are 10,10,12,10 respectively, of which exactly four survive the first local filter. For k=10 the four triples are
```
(327680,720896,983040)
(262144,524288,786432)
(283989,546133,808277)
(87381,611669,873813)
```
The published depth-nine width60 witness is in family D, whose depth-nine tuple is (21845,152917,218453); direct application of that word to all four possible marked selectors identifies precisely this group. The depth-nine or ten first width is not proved here. This reduction is useful for the ongoing deficit-three shortest-word search because it avoids considering unrelated subsets of initially rare states. In a finite capped run at k8/9/10 with 350k/150k/150k states, generic uncolored deficit-three BFS remained incomplete; the capped exploration is not an impossibility certificate.

## Exact reproduction

The initialized register transition and actual guess grouping are the same as Cauchy's. The following two routines enumerate candidate selectors and test the named two-color languages. A returned cap is *not* an absence proof. For depths 2–6 the tests complete (some stop at first witness). For later depths use budget=2 only to certify immediate rejection or retain a candidate; it explicitly does not close the residual language.

```js
function init(k,D){const N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),M=new Uint32Array(N),C=new Int32Array(N).fill(-2),marks=new Map;let mask=4**Math.max(0,k-2)-1;for(let u=0;u<N;u++){let pref=[],s=0;for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let b of pref){a=G(b,a);e.push(a>>1)}pref=e;s|=a<<(2*j)}M[s]++;if(M[s]<=D){if(!marks.has(s))marks.set(s,[]);marks.get(s).push(u)}else if(M[s]===D+1)marks.delete(s);let c=u&mask;if(C[s]===-2)C[s]=c;else if(C[s]!==c)C[s]=-1}
let by=new Map;for(let s=0;s<N;s++)if(M[s]&&M[s]<=D&&C[s]>=0){if(!by.has(C[s]))by.set(C[s],[]);by.get(C[s]).push([s,M[s]])}let selectors=[];for(let [c,R] of by){function rec(i,z,w){if(w===D){selectors.push({states:z.slice(),guesses:z.flatMap(s=>marks.get(s)).sort((a,b)=>a-b)});return}for(let j=i;j<R.length;j++)if(w+R[j][1]<=D){z.push(R[j][0]);rec(j+1,z,w+R[j][1]);z.pop()}}rec(0,[],0)}return {N,M,selectors}}
function test(k,budget=200000,allowed=null){let {N,M,selectors}=init(k,3),G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),T=[new Uint32Array(N),new Uint32Array(N)];for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}T[y][s]=t}
 if(allowed){let good=new Set(allowed.map(x=>x.join()));selectors=selectors.filter(({guesses})=>good.has(guesses.map(g=>g>>2).sort((a,b)=>a-b).join()))}
 let U=[];for(let s=0;s<N;s++)if(M[s])U.push(s);const wide=k>8,seen=new Uint8Array(N);function key(m,u){let a=[m.length];for(let s of [...m,...u]){if(wide)a.push(s>>16);a.push(s&65535)}let q=[];for(let i=0;i<a.length;i+=30000)q.push(String.fromCharCode(...a.slice(i,i+30000)));return q.join("")}
 let res=[];for(let {states,guesses} of selectors){let W=key(states,U.filter(x=>!states.includes(x))),S=[W],I=new Set(S),P=[-1],Y=[-1],ans=null,pruned=0,cap=false;for(let h=0;h<S.length;h++){let a=S[h],n=a.charCodeAt(0),z=1+n*(wide?2:1),dec=j=>wide?(a.charCodeAt(j)*65536+a.charCodeAt(j+1)):a.charCodeAt(j);for(let y=0;y<2;y++){let marks=[];for(let j=1;j<z;j+=wide?2:1){let q=T[y][dec(j)];if(!marks.includes(q))marks.push(q)}marks.sort((a,b)=>a-b);let unmarked=[],ok=true;for(let j=z;j<a.length;j+=wide?2:1){let q=T[y][dec(j)];if(marks.includes(q)){ok=false;break}if(!seen[q]){seen[q]=1;unmarked.push(q)}}for(let q of unmarked)seen[q]=0;if(!ok){pruned++;continue}if(unmarked.length===1&&unmarked[0]===0){let a=[y],j=h;while(P[j]>=0){a.push(Y[j]);j=P[j]}ans=a.reverse().join("");break}unmarked.sort((a,b)=>a-b);let zkey=key(marks,unmarked);if(!I.has(zkey)){if(S.length>=budget){cap=true;break}I.add(zkey);S.push(zkey);P.push(h);Y.push(y)}}if(ans!==null||cap)break}
 res.push({guesses,states,ans,n:S.length,pruned,cap});}
 return res}
let allowed=null;
for(let k=2;k<=10;k++){
 let budget=k<=6?100000:2, results=test(k,budget,allowed);
 if(k<=6&&results.some(r=>r.cap))throw Error("incomplete low depth");
 let live=results.filter(r=>r.ans||r.cap);
 if(live.length!==(k===2?3:4))throw Error("selector count");
 console.log(k, live.map(x=>[x.guesses,x.ans?.length??"candidate"]));
 allowed=live.map(x=>x.guesses);
}
```
Recorded smallest words and actual selectors for k≤6:
```json
[{"k":2,"accepted":[{"guesses":[5,11,15],"width":12,"word":"000100010011"},{"guesses":[1,9,13],"width":9,"word":"101010011"},{"guesses":[4,8,12],"width":8,"word":"01010011"}]},{"k":3,"accepted":[{"guesses":[20,44,60],"width":18,"word":"011101111010111011"},{"guesses":[16,32,48],"width":18,"word":"011001111000111011"},{"guesses":[17,33,49],"width":18,"word":"011010010010111011"},{"guesses":[5,37,53],"width":19,"word":"1011001111000111011"}]},{"k":4,"accepted":[{"guesses":[80,176,240],"width":28,"word":"0000010010001000010100010011"},{"guesses":[64,128,192],"width":24,"word":"001010010100000000010011"},{"guesses":[69,133,197],"width":30,"word":"100000010010001000010100010011"},{"guesses":[21,149,213],"width":25,"word":"1001010010100000000010011"}]},{"k":5,"accepted":[{"guesses":[320,704,960],"width":32,"word":"00011111101101100010101101111011"},{"guesses":[256,512,768],"width":30,"word":"011011110000010111101101111011"},{"guesses":[277,533,789],"width":34,"word":"1000011111101101100010101101111011"},{"guesses":[85,597,853],"width":31,"word":"1011011110000010111101101111011"}]},{"k":6,"accepted":[{"guesses":[1280,2816,3840],"width":40,"word":"0000000100000101000000101111001000010011"},{"guesses":[1024,2048,3072],"width":41,"word":"00000001000111001000000101111001000010011"},{"guesses":[1109,2133,3157],"width":39,"word":"100000100000101000000101111001000010011"},{"guesses":[341,2389,3413],"width":42,"word":"100000001000111001000000101111001000010011"}]}]
```

Three fresh archive connections:
- [S157 strong one-apex modular universality](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session157_gaps_20261103/universal/NOTE.md) obtains all congruence targets without exact integer coverage; similarly a prefix that passes the selector test is not necessarily realized by a complete width.
- [S189 source-relative dyadic thickening](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session189_response_frontier_20261104/thickening/PROOF.md) keeps physical source modules and named descendants in the comparison. Here inherited actual terminal tuples are the hidden labels that a multiplicity-only cap loses.
- [S254 count-preserving padding and derivative alias](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session254_four_frontiers_20261111/SYNTHESIS.md) distinguishes a normalized observer from a legal continued state. The candidate ladder removes immediate impossibilities; unrestricted recursive success remains to be proved.

The next problem is an all-depth proof or disproof of the four-selector recurrence and a shortest-word computation constrained to these candidates. No inference to the impulse center-column prizes.
