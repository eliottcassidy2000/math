# The minimal failure obstructions are pairs on the four-class flag frontier

A radius-two Hamming neighborhood does not in general have a pairwise intersection test. For the eleven reserve profiles on the [sharp four-class frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md), however, **every inclusion-minimal set of dangerous worlds that between them kill all four classes is a pair**. Thus at a fixed bank the exact criterion is that the projected truth words of those pairs have distance at least five. This is not a claim that arbitrary Hamming balls are Helly. It holds here because the *class-kill masks* already reduce the obstruction to two worlds before comparing truth words. The same pair list also determines whether a partially answered adaptive branch can stop: it cannot stop if both worlds of a conflicting pair still fit within the lie budget.

## The unique six-read profile has eight named banks

Write b1,b2,b3 for the three distinct reserve labels at site 64, a for the single guard at 46, and d1,d2 for the two guards at 161. The four dangerous worlds have full loss supports and kill masks as follows (order of class bits as in the frontier):
```
37: {3,41,two guards at 37}     kills 12
46: {3,5,11,a}                  kills 13
64: {3,b1,b2,b3}                kills 14
161:{5,17,d1,d2}                kills 5
```
Only pairs 46–64 and 64–161 kill all four. Their symmetric differences are B ∪ {b1,b2,b3} and D ∪ {b1,b2,b3}, where B={5,11,a}, D={3,5,17,d1,d2} and B∩D={5}. A six-read bank must hit each difference at least five times. If it takes two or fewer of the b's, the union of the two demands requires at least seven total reads. With all three b's, three slots remain; they have to include 5, one of {11,a}, and one of {3,17,d1,d2}. Therefore there are **exactly eight** six-read banks for any physical labeling of the profile. A simple decoder needs only classes 1 and 2 (counting from one): choose class 1 when the report is within two of the projected site-64 word, and class 2 otherwise. The published physical cap-181 bank takes 11 and 3 as the two optional labels.

## Full census

In the published profile order the minimum fixed-read counts and the numbers of named minimum banks are respectively
```
(12,90), (10,18), (10,150), (7,9), (9,90), (11,24),
(10,18), (6,8), (7,9), (10,150), (9,20).
```
Reserve labels at a variable site are distinct coordinates, even when they have the same truth column. Constant coordinates cannot appear in a minimum fixed bank, since removing one does not reduce any conflicting pair's distance. The verification generates worlds directly from the four base residue vectors. As in the frontier, sites with fewer than five suppliers are variable ones, their guards are distinct across sites, and every dangerous support has size four. This is a census of the eleven specified profiles and not of every cap-109 class or of any actual sequence of prime endpoints.

Related archive mechanisms: [rooted cycle codes](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keep otherwise hidden contacts separate; [guarded code compression](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates exact coordinate multiplicities; [integral Ferrers exchange cuts](https://github.com/eliottcassidy2000/absolute-shtuka/commit/42240c06dad25887a2a71b418da57defa59b5c05) distinguish local pair obstructions from aggregate coverage, though their lattice is not this Hamming game.

```js

const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);

const V=X.map(x=>starts.map(y=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n)));
const W=V.flatMap((q,i)=>q.some(x=>String(x)!==String(q[0]))?[[X[i],q]]:[]);
function make(a){
 const worlds=new Map();for(let j=0;j<W.length;j++){let [x,U]=W[j];for(let c=0;c<4;c++){const S=[...U[c],...Array.from({length:a[j]},(_,i)=>10000+j*100+i)];if(S.length<4)throw Error('short');if(S.length>4)continue;const k=S.join(),p=worlds.get(k)??{S,b:0,hit:[]};p.b|=1<<c;p.hit.push([x,c]);worlds.set(k,p);}}
 const Q=[...new Set([...worlds.values()].flatMap(w=>w.S))];return {worlds:[...worlds.values()],Q};
}
const result=(()=>{
const L=[[1,0,2,2,3,3,4,4,4,2],[1,0,2,2,3,3,4,4,4,3],[1,0,2,2,3,4,4,4,4,2],[1,0,2,2,4,3,4,4,4,2],[1,0,3,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,3],[2,0,2,1,3,4,4,4,4,2],[2,0,2,1,4,3,4,4,4,2],[2,0,2,2,3,3,4,4,4,2],[2,0,3,1,3,3,4,4,4,2]];
let R=L.map((a,k)=>{let {worlds,Q}=make(a),n=worlds.length;const f=s=>worlds.reduce((b,w,i)=>b|(s>>i&1?w.b:0),0);let M=[];for(let s=1;s<1<<n;s++)if(f(s)===15&&worlds.every((_,i)=>!(s>>i&1)||f(s^(1<<i))!==15))M.push(worlds.flatMap((_,i)=>s>>i&1?[i+1]:[]));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};const bits=worlds.map(w=>Q.reduce((b,q,i)=>b|(w.S.includes(q)?1<<i:0),0));const diff=M.map(([i,j])=>bits[i-1]^bits[j-1]);
let min=Q.length+1,banks=[];for(let s=1;s<1<<Q.length;s++){let l=pc(s);if(l>min||diff.some(w=>pc(w&s)<5))continue;if(l<min){min=l;banks=[];}banks.push(Q.filter((_,i)=>s>>i&1));}
return {k,M,min,banks};});
return R;
})();
const want=[[12,90],[10,18],[10,150],[7,9],[9,90],[11,24],[10,18],[6,8],[7,9],[10,150],[9,20]];
if(!result.every((x,i)=>x.min===want[i][0]&&x.banks.length===want[i][1]&&x.M.every(y=>y.length===2)))throw Error('census');
const A=[10400,10401,10402,5],B=[11,10300],C=[3,17,10900,10901];
const get=a=>a.slice().sort((x,y)=>x-y).join();
const given=B.flatMap(b=>C.map(c=>get([...A,b,c]))).sort().join('|');
if(result[7].banks.map(get).sort().join('|')!==given)throw Error('six-read shape');

```
