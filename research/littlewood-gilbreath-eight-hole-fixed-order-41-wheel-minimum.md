# The short eight-hole lift is unique when the tape order stays fixed

[Riemann's shorter lift](https://github.com/eliottcassidy2000/math/blob/2e8f0a4659dcfb5b0ca42bf920eec70616941785/research/riemann-gilbreath-eight-hole-conflict-shorter-lift.md) retains Parmenides's eight named holes on A,c,A,C,C. Here is the exact minimum within that **fixed order**, with the original residues through 41 and the named shifts modulo 97. The minimum start spread is **3,797,961,833,272,989,508**, and just one lift attains it. In contrast, [Paley's reordered lift](https://github.com/eliottcassidy2000/math/blob/c9fa6f3a293aa8b76ce1b0875913c5a5affb251e/research/gilbreath-eight-hole-conflict-least-reordered-lift-through-41.md) reaches 2,898,900,529,846,303,108. Thus the improvement in that residue family genuinely changes the order; it cannot be recovered by simply trimming the original-order lifts.

## Exhaustive certificate

Fix first start zero and put M=41#. Each further start is its original start plus M times its prescribed multiplier residue modulo 97. The residues are (39,52,22,67), and successive progression indices are (68,87,109,128) at the minimum. This lists every positive candidate up to Riemann's supplied cap: subtracting even one 97M stride from the least nonnegative-residue lift would give a negative start for any of the noninitial blocks.

Append blocks in the original order while respecting disjoint spans. At each prefix retain its occupied mask at each unlocked prime through 243 after including all the chosen holes. If it covers a whole wheel at any of those primes except 97, reject it, since no later block can reopen a residue. The primes through 41 already have a joint missing class by the original compatible placement; the 97-coordinate is fixed to give exactly the eight-hole conflict; primes larger than 243 cannot fill. The search visits exactly 1, 90, 397, 61, 1 surviving prefixes at one through five blocks. Hence no shorter lift in this fixed-order residue family and no second tie. This is a finite congruence result, not a bound across other low-prime choices or an actual prime occurrence.

```js
function replay(){
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]], T=[0,5,0,2,2], base=[0,2346030053736,2626695451380,4018959046228,5793662827078], H=[[4,12],[2,282],[2,94],[1,162],[5,200],[4,168],[2,126],[3,162]];
const P=Array.from({length:242},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const M=P.filter(p=>p<=41).reduce((x,p)=>x*BigInt(p),1n), R=[0,56,22,8,64], r=Number(M%97n),
rr=base.map((s,i)=>{let j=0;while((s%97+j*r)%97!==R[i])j++;return j;});
const L=P.filter(p=>p>41&&p!==97);
const C=T.map((j,i)=>X[j].concat(H.filter(x=>x[0]===i+1).map(x=>x[1])));
const F=L.map(p=>(1n<<BigInt(p))-1n);
const K=L.map(p=>{const m=Number(M%BigInt(p));return C.map((O,i)=>Array.from({length:p},(_,t)=>O.reduce((z,o)=>z|1n<<BigInt((o+base[i]+(rr[i]+97*t)*m)%p),0n)));});
const cap=3797961833272989508n, lattice=(i,t)=>BigInt(base[i])+BigInt(rr[i]+97*t)*M;
const V=rr.map((r,i)=>Array.from({length:1+Number((cap-lattice(i,0))/(97n*M))},(_,t)=>lattice(i,t)).filter(n=>n<=cap));
let ans=null,lim=cap,nodes=[0,0,0,0,0],best=[];
function rec(i,S,P0,tape){
 nodes[i-1]++;
 if(i===5){if(P0<lim||ans===null){ans=tape.slice();lim=P0;best.push(tape.map((t,j)=>String(V[j][t])));}return;}
 let lo=0;while(lo<V[i].length&&V[i][lo]<=P0+BigInt(X[T[i-1]].at(-1)))lo++;
 for(let t=lo;t<V[i].length&&V[i][t]<=lim;t++){
  let failure=false,N=[];for(let j=0;j<L.length;j++){const z=S[j]|K[j][i][t%L[j]];if(z===F[j]){failure=true;break;}N.push(z);}
  if(failure)continue;
  tape.push(t);rec(i+1,N,V[i][t],tape);tape.pop();
 }
}
rec(1,L.map((_,j)=>K[j][0][0]),0n,[0]);return {nodes,lim:String(lim),ans,best,rr};

}
const r=replay();
if(String(r.nodes)!=="1,90,397,61,1"||r.lim!=="3797961833272989508")throw Error("census");
console.log(r);
```
