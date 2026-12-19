# Fixed-bank upgrade frontier for the one-bit local checksum

For cap-14 width seven trust the [first-child checksum](https://github.com/eliottcassidy2000/math/blob/55bef30349ba0aeb5043f2db8bf113bebe2ca0d5/research/hardy-gilbreath-one-local-checksum-replaces-span.md) and parity, and permit one erroneous comparison. Give the fresh second-bit bank a required pairwise distance \(d\) after that transcript (so \(d=2t+e+1\) corrects \(t\) fresh lies and \(e\) erasures). Here the bank is fixed before any reports.

On both the wheel and **actual consecutive primes**, exact sizes for demands 1 through 4 are **4, 6, 9, 13**. Demand 5 is impossible even with the full plane. There are 78, 3, 2, and 115 optimal banks respectively. **Exactly three** of the 78 initial optima extend through all four demands while staying optimal at every stage. An example uses successive row-major bit masks 2703360, 19480832, 154747138, 221864738. This differs from the [mod-5 span bank](https://github.com/eliottcassidy2000/math/blob/94b014799c5116ea39dad08aaa51825b1f1aa028/research/gilbreath-wrong-sign-upgrade-penalty-actual-primes.md), where no optimal first bank can be retained to demand 3 at its optimum size.

There are 397 unlike-hit wheel pairs after imposing equality of the checksum and overlapping sign-error balls. Their 158 disagreement masks reduce to 46 inclusion-minimal masks. **Each of the 46 is realized on actual consecutive primes**. Thus every fixed-bank feasibility and every nesting statement agrees between the models here, not just the minimum sizes.

Replay: take the [radius-one enumeration](https://github.com/eliottcassidy2000/math/blob/576d164e3cf0ab40f58ab45812b4e1484600aba9/research/hardy-gilbreath-width-seven-wrong-sign-first-third-bit.md) through construction of `pairs`, before its `function third`, then append the following. Every marked and intervening value is checked by trial division; branching on any unmet mask is exhaustive because each feasible completion must choose a bit from it.

```js
const witness={"24834":[["3266333",41667337],["3466333",847493]],"810583":[["3215136",100693267],["5435334",5505673]],"1876740":[["3343321",24071],["3363321",44588617]],"2053704":[["3334336",1825661],["3336334",11697431]],"4015624":[["1231323",1749257],["1237323",136847351]],"4015639":[["1237323",136847351],["3453123",683447]],"4015670":[["3451543",6691457],["3231323",246913]],"4015732":[["3213543",12183631],["3237321",2341]],"4109114":[["2135435",132424177],["2373215",4046443]],"16175672":[["3451231",183473],["3453451",2910203]],"16175687":[["1215453",6582461],["3435451",780803]],"30720518":[["1215432",121494881],["5435432",5587489]],"30720536":[["3451233",34400117],["3453433",27271793]],"32080908":[["3321543",53755951],["3343543",878147]],"32080944":[["2345121",69463],["2345345",2910199]],"32141612":[["2132346",16484227],["2154326",338263]],"59967584":[["3245612",2846731],["3245634",47706013]],"112269344":[["3234515",16625737],["3234531",26555647]],"112269392":[["1234357",12042671],["1234515",21557]],"112396384":[["1234515",21557],["1234537",55661]],"123247662":[["2121515",8101777],["2343531",664579]],"123247696":[["4321357",39341033],["4321515",422069]],"124137236":[["3343533",7658621],["3363733",37089797]],"172476955":[["2124533",7170763],["4326733",11562623]],"172476967":[["4326732",3122939],["6542312",482401987]],"172481048":[["2124536",23053],["2126732",75971257]],"175733036":[["4534353",27416009],["4512373",27464999]],"175733084":[["4512373",27464999],["4534531",3098699]],"175803472":[["2345154",149100433],["2345312",26555653]],"175803496":[["4321354",182819543],["4323732",152815973]],"175859996":[["4512151",13338953],["4534351",8232509]],"194185232":[["1234356",14759861],["1234512",8396777]],"194185248":[["4321243",1979],["4321267",45273443]],"214458628":[["2132343",15293947],["6512343",9285379]],"214668332":[["3212673",35124361],["3234653",31139467]],"214668336":[["3212453",5377357],["3212673",35124361]],"214668360":[["3321662",5431801],["3323664",172862407]],"214668368":[["3212435",1987],["3212673",35124361]],"217498232":[["3451215",78144527],["3453433",27271793]],"217502278":[["3215451",20176327],["3435453",44185403]],"217502296":[["3453435",4946003],["3451237",25349117]],"219980555":[["2373234",31240789],["4531234",8982863]],"220157483":[["1237326",5124011],["3435346",51765737]],"220157492":[["3213546",110914081],["3237326",3329707]],"220157527":[["1237326",5124011],["3453124",708017]],"220200960":[["1243323",282677],["1243327",91367]]};
const z=w=>[2,3,4,5].includes(Math.abs(w[1]-w[0])), pc=n=>n.toString(2).replaceAll("0","").length;
const P=[...pairs.values()].filter(({u,v})=>z(u.w)===z(v.w));
const M=[...new Set(P.map(({u,v})=>u.b^v.b))].sort((a,b)=>pc(a)-pc(b));
const I=M.filter((a,i)=>!M.slice(0,i).some(b=>(a&b)===b));
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function verify(w,n){const t=[...w].map(Number);if(!prime(n)||t.length!==7||t.some(x=>x<1||x>7)||t.filter(x=>x>4).length>2)throw Error("start");for(const g of t){for(let j=1;j<2*g;j++)if(prime(n+j))throw Error("interloper");n+=2*g;if(!prime(n))throw Error("endpoint");}return [measure(t),z(t)];}
const hd=(a,b)=>[...a].filter((x,i)=>x!==b[i]).length;
for(const m of I){
 const [[w,n],[v,k]]=witness[m],[[a,b,c],z1]=verify(w,n),[[d,e,f],z2]=verify(v,k),[p,s]=a.split("/"),[q,t]=d.split("/");
 if(p!==q||z1!==z2||hd(s,t)>2||c===f||(b^e)!==m)throw Error("pair");
}
function solve(d,start=0){
let best=29,out=[],seen=new Set();
function f(m,k){
 if(k>best||seen.has(m))return;seen.add(m);
 let z=0,e=0,s=Infinity;
 for(const a of I){const nn=d-pc(m&a);if(nn<=0)continue;const q=a&~m,j=pc(q)-nn;if(j<0||k+nn>best)return;if(j<s){z=q;e=nn;s=j;}}
 if(!z){if(k<best){best=k;out=[]}out.push(m);return;}
 if(!s){f(m|z,k+e);return;}
 while(z){const b=z&-z;z^=b;f(m|b,k+1);}
}
f(start,pc(start));return [best,out];
}
const R=[1,2,3,4].map(d=>solve(d));let L=R[0][1].map(x=>[x]),C=[L.length];
for(let j=1;j<R.length;j++){L=L.flatMap(q=>R[j][1].filter(x=>(x&q.at(-1))===q.at(-1)).map(x=>[...q,x]));C.push(L.length);}
if(P.length!==397||M.length!==158||I.length!==46||JSON.stringify(R.map(([n,a])=>[n,a.length]))!=="[[4,78],[6,3],[9,2],[13,115]]"||C.join(",")!=="78,10,6,156"||new Set(L.map(q=>q[0])).size!==3||solve(5)[0]!==29)throw Error("bank");
```

Finite first-hit readout, not the prime-2 wall.
