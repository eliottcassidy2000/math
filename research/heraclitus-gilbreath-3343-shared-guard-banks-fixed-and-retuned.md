# 37 fixed or 29 retuned shared guards for the 3343 envelope

This answers the comparison with [Hardy's 36 shared guards for Euclid's 4243 envelope](https://github.com/eliottcassidy2000/math/blob/6cc18c6a1e227674abd56e5c24c49678ae0827a9/research/hardy-gilbreath-mixed-quartets-sharp-shared-guard-bank.md). Use the **same 3343-history** cap-11, 76-gap envelope from [the independent witness](https://github.com/eliottcassidy2000/math/blob/579ddaea342e71754a082425c3689fe5b1938f80/research/heraclitus-gilbreath-mixed-quartets-shortest-all-prime-envelope.md). The comparison is about common composite guards outside the 81 retained-envelope sites, before choosing a branch.

| Phases through 79 on the 3343 envelope | Uncovered exterior sites | Largest premium over pairs | Exact shared guards |
|---|---:|---:|---:|
| As originally published | 85 | 11 | 37 |
| Keep phases through 37, retune 41–79 as below | 65 | 8 | 29 |

Thus **with both published phase lists held fixed, 3343 costs one more than 4243, not less**. With the specified rephasing on 3343, the exact cost is 29 for that rephased instance. This does not optimize over all phase lists or compare both envelopes under free rephasing.

The replacement root phases, all still avoiding the entire envelope, are
```
[[41,19],[43,19],[47,34],[53,34],[59,55],[61,54],[67,8],[71,25],[73,5],[79,67]]
```
No tape, physical span, or fourth-row observation changes.

For the lower bounds, assign each uncovered site to a single guard and charge two sites per guard plus `size−2` only for groups of size ≥3. Groups must be disjoint and primes distinct. The only primes that can cover two or more sites are ≤625 in half-offset coordinates. Enumerating all envelope-avoiding residue groups and disjoint choices of their subsets of size at least three gives the two displayed maximum premiums. Therefore 36 guards in the first instance cover at most 83<85 sites, and 28 in the second at most 64<65. The explicit banks below reach the lower bounds.

## Certificate

In either bank, `[p,offsets]` means choose root phase −2 times its first offset modulo p. All offsets in that list have the same class, and no envelope site has it. The bank is common to all sixteen branches. For a **chosen** branch, its four omitted interior sites lie among offsets 280,282,283,285,343,345,346,348, a range of 68, so primes >81 cannot guard two of those points at once. Four extra distinct primes above the full physical span suffice and are necessary in this two-stage model. Total counts are thus 41 or 33, with the common phases through 79 already supplied. This does not make the retained sites prime, or allow two different branches to be consecutive at a single root.

```js
const U=[0,10,21,31,40,51,58,67,78,88,96,106,115,126,136,147,157,168,178,187,192,201,210,220,231,241,252,262,267,271,273,277,280,283,288,291,295,306,316,327,330,333,337,340,343,346,351,355,357,361,372,382,390,397,408,418,427,438,448,456,466,477,486,495,505,516,526,535,546,555,565,576,586,597,606,616,625,348,345,285,282];
const originalS=[1,7,12,22,45,46,63,66,82,85,87,103,108,112,121,123,130,141,142,148,150,156,165,177,180,183,190,205,207,217,222,225,235,238,240,243,253,261,268,297,310,312,313,331,373,375,378,381,387,388,403,415,420,430,441,442,453,463,465,472,478,480,481,483,492,498,511,513,520,522,525,528,532,541,543,558,568,571,583,592,603,610,612,613,618];
const retunedS=[1,7,22,33,45,46,57,66,70,82,87,91,100,103,108,112,121,123,148,150,177,183,190,205,207,222,225,235,240,256,261,268,310,318,373,375,381,385,387,388,396,403,411,420,423,430,441,463,478,481,483,492,498,511,525,540,541,543,558,568,582,603,610,612,613];
const originalBank=[[101,[7,108,310,613]],[107,[190,297,511]],[97,[222,513,610]],[103,[66,375,478]],[109,[156,483,592]],[127,[141,268,522]],[137,[207,481,618]],[139,[103,381,520]],[149,[165,463,612]],[179,[46,225,583]],[349,[183,532]],[307,[123,430]],[211,[388,177]],[193,[373,180]],[163,[403,240]],[151,[238,87]],[167,[313,480]],[281,[217,498]],[239,[253,492]],[223,[12,235]],[181,[387,568]],[421,[150,571]],[89,[415,148]],[131,[261,130]],[83,[45,543]],[409,[63,472]],[199,[243,442]],[419,[420,1]],[359,[441,82]],[353,[112,465]],[173,[205,378]],[229,[541,312]],[443,[85,528]],[241,[121,603]],[227,[331,558]],[431,[22,453]],[383,[142,525]]];
const retunedBank=[[101,[108,310,411,613]],[103,[87,190,396]],[113,[46,385,498]],[127,[7,261,388]],[137,[70,207,481]],[139,[66,205,483]],[179,[45,403,582]],[1259,[225]],[433,[177,610]],[83,[183,100]],[163,[123,612]],[257,[235,492]],[89,[478,33]],[109,[103,430]],[199,[420,22]],[233,[381,148]],[223,[541,318]],[241,[463,222]],[167,[373,540]],[211,[57,268]],[271,[511,240]],[467,[91,558]],[131,[1,525]],[347,[256,603]],[97,[150,441]],[181,[387,568]],[151,[121,423]],[293,[82,375]],[431,[112,543]]];
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
function verify(S,bank,want){
 if(bank.length!==want||new Set(bank.map(x=>x[0])).size!==want)throw Error("bank size");
 let W=[];for(const [p,L]of bank){
  if(p<=81||!prime(p)||L.some(x=>(x-L[0])%p)||U.some(x=>(x-L[0])%p===0))throw Error("guard");
  W.push(...L);
 }
 if(W.sort((a,b)=>a-b).join()!==S.join())throw Error("cover");
}
verify(originalS,originalBank,37);verify(retunedS,retunedBank,29);
function premium(S){
 const P=[];for(let p=83;p<=625;p++)if(prime(p)){
 const bad=new Set(U.map(i=>i%p)),M=new Map;for(let x of S)if(!bad.has(x%p)){let v=M.get(x%p)||[];v.push(x);M.set(x%p,v);}
 let C=[...M.values()].filter(g=>g.length>=2);if(C.length)P.push([p,C]);
}
const B=P.map(([p,C])=>[p,C.flatMap(G=>Array.from({length:1<<G.length},(_,m)=>G.filter((_,i)=>m>>i&1))).filter(H=>H.length>=3).map(H=>({H,m:H.reduce((v,x)=>v|(1n<<BigInt(S.indexOf(x))),0n),value:H.length-2}))]).filter(x=>x[1].length).sort((a,b)=>Math.max(...b[1].map(x=>x.value))-Math.max(...a[1].map(x=>x.value)));
let best=0,all=[],ops=0;
function go(i,M,v,L){ops++;if(i===B.length){if(v>best){best=v;all=[]}if(v===best)all.push(L.slice());return}
 go(i+1,M,v,L);for(let {H,m,value} of B[i][1])if(!(m&M)){L.push([B[i][0],H]);go(i+1,M|m,v+value,L);L.pop();}
}
go(0,0n,0,[]);
 return best;
}
if(premium(originalS)!==11||premium(retunedS)!==8)throw Error("premium");
const phases=[[2,1],[3,2],[5,2],[7,2],[11,10],[13,7],[17,16],[19,2],[23,19],[29,28],[31,9],[37,25],[41,19],[43,4],[47,1],[53,2],[59,4],[61,1],[67,1],[71,3],[73,1],[79,3]];
const switched=new Map([[41,19],[43,19],[47,34],[53,34],[59,55],[61,54],[67,8],[71,25],[73,5],[79,67]]);
function external(R){return Array.from({length:626},(_,x)=>x).filter(x=>!U.includes(x)&&R.every(([p,r])=>(r+2*x)%p));}
const adjusted=phases.map(([p,r])=>[p,switched.get(p)??r]);
if(adjusted.some(([p,r])=>U.some(x=>(r+2*x)%p===0))||external(phases).join()!==originalS.join()||external(adjusted).join()!==retunedS.join())throw Error("phases");
```
