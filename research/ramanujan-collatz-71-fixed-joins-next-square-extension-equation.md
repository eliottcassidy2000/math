# A square-rival equation on the same length-71 double-chord orbit

Keep the [actual 5/13 chord Pell orbit and both length-71 cylinders](https://github.com/eliottcassidy2000/math/blob/4061f001fdf255b38b2eb9caf02b41e5b582ca74/research/ramanujan-collatz-first-double-square-shared-fresh-joins-at-71.md). Do not resample either ordinary join. For a marked reverse word with endpoint z=(a_w x+b_w)/q_w, write the landing-5 root as X/27875. The lifted square-source question is the single extra equation on that *already fixed orbit*:
    
    113 q_w · 27875² · Z² = 32 a_w X² + 27875² (113 b_w − 85 a_w).

The denominator comes from substituting x=(32(X/27875)²−85)/113. Norm, root divisibilities, real order and the reverse-word address remain marked. Equivalently this is the fiber product of three square roots of affine forms in the same x. If their finite zeros are distinct, the smooth projective model has genus one: it is a degree-eight cover of the x-line, with four branch points (the three zeros and infinity), each with four simple ramification points. This explains why another local square screen is not an integer existence proof.

## The first nontrivial continuation at landing 5

The four original witness endpoints are **7 mod 8**, so none is a square. For both landing-5 words, **EO** is the first possible square continuation of that marked inverse prefix. This is a two-letter continuation to length 73, not a statement about all possible length-73 rivals. For one extra letter, E gives 6 mod 8 and O, if legal, gives 7 mod 8. At two letters EE gives 12 mod 16; OE gives 6 mod 8; OO gives 7 mod 8. For EO, r=(4z−1)/3 and the dyadic square test passes (r=9 mod 32 here). Its O imposes one new ternary digit. It keeps the slope below one and the fresh incoming edge. On the two cylinders the refined v residues mod 3²⁹ are **46446649665569** and **52962029169245**. The ternary endpoint slope is a unit there, so the local square at 3 can be imposed by further refinement; this is not an integer square witness.

The exact endpoints for EO are respectively

    (295147905179352825856 x − 265226429636335279565) / 328256967394537077627
    (295147905179352825856 x − 295902561189381223373) / 328256967394537077627.

The first is **impossible already mod 73** jointly with the two chord squares, without a Pell exponent condition. For the second, the joint residue screen at each prime 5 through 1999 (tested separately) does not reject. It therefore supplies a concrete remaining equation, not a third square. It has three distinct finite roots; in particular the affine coefficients and offsets in either row are not proportional to either chord. The broader landing-5 search through 56 is [separately excluded](https://github.com/eliottcassidy2000/math/blob/e160ab85af47ba9c22ca821231ffc0f573ce20fc/research/collatz-landing5-square-source-with-chord13-excluded-through56.md).

An additional check on the *unextended* second 71-word: although 2 already vetoes it, a signed odd-prime bank does too. Over all sixteen norm representatives for 5/13, the common 2¹³ seed mark couples the possible source values at 17 and 41 to `(0,14),(3,8),(4,14),(4,24),(4,29),(7,24),(7,29),(7,8)`. Both marginal reads pass some phases, but no ordered pair passes both. This is another instance where independent local marks are weaker than the same-orbit read; it is not needed for the mod-8 veto.

## Replay

Load `census,unit,mul,mod` from the [compatibility-graph replay](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md). The letters and v values are taken from the first-witness replay linked above. In the following code the affine source chart is replayed from the actual reverse words.

```js
const base=1019n+512n*3n**14n*12n,S=8192n*3n**14n;
const tab=[["693064755647","00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],["7208444259323","00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"]];
const inv=(a,p)=>{for(let x=1n;x<p;x++)if(mod(a*x,p)===1n)return x;throw Error("unit");};
function endpoint(j,w){
 let [a,b,q]=j===5?[81n,85n,32n]:[19683n,44143n,8192n];
 for(const c of w){a*=2n;b=2n*b-(c==="1"?q:0n);if(c==="1")q*=3n;}
 while(a%2n===0n&&b%2n===0n&&q%2n===0n){a/=2n;b/=2n;q/=2n}
 return [a,b,q];
}
const ends=tab.map(([r,w5,w13])=>[endpoint(5,w5),endpoint(13,w13)]);
for(const [a,b,q] of ends.flat())if(a%8n||mod(b*inv(q,8n),8n)!==7n)throw Error("odd-square veto");
const eo=ends.map(([[a,b,q]])=>[4n*a,4n*b-q,3n*q]);
for(let i=0;i<2;i++){
 const [a,b,q]=eo[i],x=base+S*[46446649665569n,52962029169245n][i],h=S*3n**29n;
 if((a*x+b)%q||a*h%q||a*h/q%3n===0n||mod((a*x+b)/q,16n)!==9n||
 !(0n<(a*x+b)/q&&(a*x+b)/q<x&&a<q))throw Error("continuation");
}
const sq=p=>new Set(Array.from({length:Number(p)},(_,i)=>BigInt(i*i)%p));
function shared(t,p){
 const z=sq(p),Q=[[113n,85n,32n],[27875n,44143n,8192n],t].map(([a,b,c])=>[a*inv(c,p)%p,mod(b*inv(c,p),p)]);
 for(let x=0n;x<p;x++)if(Q.every(([a,b])=>z.has((a*x+b)%p)))return true;
 return false;
}
if(shared(eo[0],73n))throw Error("73 veto");
for(let p=5;p<=1999;p+=2){
 let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0){prime=false;break;}
 if(prime&&!shared(eo[1],BigInt(p)))throw Error("unexpected local veto");
}
const t=census.find(x=>x.name==="5,13"),u=unit(t.D),m=8192n*17n*41n,
 ia=inv(t.a,m),[A,B,Q]=ends[1][0],P=[17n,41n].map(p=>[p,inv(113n,p),inv(Q,p),sq(p)]);
let pairs=new Set,rayCount=0;
for(const {d,states} of t.tab)for(const s of states)if(s.hits.length){
 rayCount++;const [,X,Y]=s.hits[0],start=[mod(d*X,m),mod(d*Y,m)];let v=start,n=0,h=0;
 do{
  let [x,y]=v,r=x*ia%m;
  if(y%16n===0n&&mod(32n*r*r-85n-113n*base,8192n)===0n){
   h++;const w=P.map(([p,i,j])=>mod((A*mod((32n*r*r-85n)*i,p)+B)*j,p));pairs.add(w.join());
   if(w.every((x,i)=>P[i][3].has(x)))throw Error("odd bank");
  }
  v=mul(v,u,t.D,m);n++;
 }while(v.join()!==start.join());
 if(n!==4096||h!==512)throw Error("orbit length");
}
if(rayCount!==16||[...pairs].sort().join(";")!=="0,14;3,8;4,14;4,24;4,29;7,24;7,29;7,8")throw Error("joint board");
```
