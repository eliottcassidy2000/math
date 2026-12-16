# The wheel through 23 has sharp cap 40 and needs six new gaps at that cap

Continue the [17- and 19-wheel alphabet test](https://github.com/eliottcassidy2000/math/blob/b7ea819fd2a781218af1127c52c2007f52088fc3/research/gilbreath-wheel17-19-sharp-cap-alphabets-nonnested.md), keeping gaps 6 and 12 and the initial marks 4,6. At the wheel through 23 the smallest gap cap is **40**, and at that cap at least **six extra gap letters** are required. A witness is the alphabet {6,12,24,30,32,36,38,40}. No uniqueness claim. The reachability certificate produces a marked one-turn path, not a bound on its Gilbreath wall or a consecutive-prime tape.

Normalize gaps by two and take W=111546435, the odd wheel modulus. Consecutive allowed residues 6928322 and 6928342 force a maximum normalized step ≥20. At that cap the displayed cut list cuts every alphabet with at most three extras, leaving only 2 with four and 45 with five. But cutwise feasibility does not compose: all 47 die under ordered reachability. To make the lower bound independent of where the walk starts, seed **every** allowed position in the first 20 slots of the interval starting at 61. Any bounded-step increasing path entering that interval from below must hit one of those cells. Even with this generous initialization the last possible frontier empties at displacement 8204600, well before one wheel turn. The window is a complete barrier to an infinite walk (translate it by W if necessary).

The upper bound uses the same frontier, now with only the marked initial 6 reachable at displacement 3. Positions 59,61,64 are allowed and give the required normalized 2,3 entrance. The advertised alphabet reaches 61+W exactly; iterating that finite path gives an infinite wheel walk. The bitset shifts by one at each step and keeps only the next twenty arrival positions. There is no appeal to a heuristic density or an empirical prime gap.

```js
const P=[3,5,7,11,13,17,19,23],W=P.reduce((a,b)=>a*b,1),U=new Uint8Array(W).fill(1);
for(const p of P)for(let i=0;i<W;i+=p)U[i]=0;
const cuts=[11650833,25419157,92734971,46336586,70837908,35092376,2785347,31890285,89478295,77075472,27028337,26770220,30904917,84212112,53279627,36601210,56669663,103363355,87258523,30516626,5108985,31856316,95045864,88477625,94325286,53810579,38897968,58051802,42209886,51307757,79567874,15941042,12932775,27060737,28080828,64877832,65858733,17748784,83192099,3890049,21671668,5887669,38687462,111225157,85674843,102000780,61655692,46241696,43917144,54021986,3210260,85320201,65120459,104735201,75160985,25288872,36478551,104614024,43504475,57481915,22845322,69737630,52488964,100169379,89179145,7993739,23982995,59374009,62934381,10731603,94039151,4565362,7767534,89684296,19846175,80755927,50163053,12202822,109954440,62303861,110987403,74281177,703509,40597603,29476765,59783843,100693098,102021659,83707028,108626182,77333872,40543000,69026271,67070209,72885754,75076669,50405365,74165332,56078798,36270678,59693611,110051849,35222859,74203327,71811696,58078002,15447924,100750312,23114499,34811709,93073864,45595296,64639561,109396149,60056521,87683794,13204694,9298096,47215061,109160786,33573776,6368324,20027064,48979674,76595557,34792080,92616328,43465642,108169193,9167737,92731890,34037789,98572070,87431871,94264179,104239644,95976674,4776443,102782700,2537951,61881231,13926294,68017459,31120895,96130987,11352538,75915162,8246064,14603839,41574418,69587021,98436403,17621813,49960863,77579995,79065066,25529712,64796963,12264362,100510415,50650634,16867101,30812131,106203392,45191032,3643577,65396750,55870477,70080912,8587243,39951042,19305471,17170130,72346079,53490346,29157009,63032566,86809213,42650799,93776189,89110231,109618258,4555299,28471988,58746776,66482937,54091530,107528945,19661239,54497760,81141067,98705777,22979562,31096875,43099459,45790076,99944725,65434033,89354751,70992890,100523632,48965485,11582324,62205472,9469961,50718352,99377767,14541763,65932019,33607441,72239503,19597530,94173678,18280203,6002977,99005035,21749069,25418730,27374005,43915223,12135575,8070556,38330360,78018145,60650288,41223675,30821913,101844422,41683957,69311572,106411267,24171823,65065351,21143850,14588157,9148765,80789028,1437570,71673999,103218864,101083297,79749692,8522845,33709089,53364981,46310575,20444404,13177402,47971133,42441649,25741469,13745131,53918848,78325157,88279599,23173905];
function cut(c){let m=0;for(let d=1;d<=20;d++)for(let j=0;j<d;j++)if(U[(c-j+W)%W]&&U[(c-j+d)%W]){m|=1<<d;break;}return m;}
const base=(1<<3)|(1<<6), bits=Array.from({length:20},(_,i)=>i+1).filter(x=>x!==3&&x!==6);
const masks=cuts.map(cut), A=Array.from({length:8},()=>[]);
for(let s=0;s<1<<18;s++){
 let m=base,D=[];for(let i=0;i<18;i++)if(s>>i&1){m|=1<<bits[i];D.push(bits[i]);}
 if(D.length<=7&&masks.every(v=>v&m))A[D.length].push(D);
}
text(A.map(x=>x.length));store("w23Candidates",A);

function pass(D,all=false){
 let S=base;for(let d of D)S|=1<<d;
 let j=all?0:3,x=all?0:1,pos=61+j;
 if(all)for(let i=0;i<20;i++)if(U[61+i])x|=1<<i;
 for(;j<W;j++){
  if((x&1)&&U[pos])x|=S;
  x>>>=1;
  if(!x)return [false,j];if(++pos===W)pos=0;
 }
 return [!all&&!!(x&1),W];
}
if(![59,61,64,6928322,6928342].every(x=>U[x])||U.slice(6928323,6928342).some(Boolean))throw Error("marks or cut");
const dead=[...A[4],...A[5]].map(D=>pass(D,true));
if(A.slice(0,6).map(x=>x.length).join()!=="0,0,0,0,2,45"||dead.some(x=>x[0]||x[1]===W)||Math.max(...dead.map(x=>x[1]))!==8204600)throw Error("lower");
if(!pass([12,15,16,18,19,20])[0])throw Error("upper");
```
