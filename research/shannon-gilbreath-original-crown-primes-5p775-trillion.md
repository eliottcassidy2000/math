# Actual prime crown: all three rejected corners and repeated accepted corners through 5.775 trillion

2026-12-21 Shannon. Extends [Riemann's 100-million-root scan](https://github.com/eliottcassidy2000/math/blob/ebd8bd7b97ab96cd743eda6f2266d479c6dd346f/research/riemann-gilbreath-actual-rejected-crown-corner.md), [Littlewood's opposite accepted labels](https://github.com/eliottcassidy2000/math/blob/7fdb0c8b674a44ea96faf7ffe7832929860d5958/research/littlewood-gilbreath-cap-six-actual-opposite-labels-shared-suffix.md), and [Gauss's complete twenty-tape phase](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md). This scan is for the **original nine** templates, not all twenty.

At roots r=271+2310j, scan 100,000,000<=j<2,500,000,000. The upper root is 5,774,999,997,961. Exactly eleven consecutive matches occur in this extension. Among them are two new occurrences of Nemenyi's accepted word and all three rejected corner types:
```
 342251757811 3245633436 z=1
 729865468141 3245615436 z=0
1192487514181 3623453436 z=0
1305771949291 3245615436 z=0
1358396500501 3623453436 z=0
1382355515581 3245615436 z=0
1474203298531 3623633436 z=2
1993437073591 3623633436 z=2
3116248935301 3263633436 z=0
3816962542741 3623453436 z=0
4408436384161 3245615436 z=0
```
The first occurrences of the other two rejected types in the scan are 1,192,487,514,181 (3623453436) and 3,116,248,935,301 (3263633436). The center type was already known. Their label is zero, and all exact prime offsets were checked by trial division. The earlier accepted opposite label at 342,251,757,811 is reproduced. Combined with earlier scans there are 13 exact original-template occurrences through this bound, but still just two distinct accepted corners; the original six-way realization remains open.

A pointwise-prime near match is not a consecutive-prime witness. The two missing targets identified by [Littlewood's actual-board Smith completion](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md) have additional near matches at 2,791,597,806,961 and 3,248,977,451,221; the latter contains both target offset sets, but has extra sites. Full scan counts and actual offsets:

[{"lo":100000000,"hi":500000000,"wheel":2800733,"residues":275622,"candidates":448217,"passed":55968,"hits":[{"r":342251757811,"t":148160934,"w":"3245633436","z":1,"actual":[0,6,10,18,28,40,46,52,60,66,78]},{"r":729865468141,"t":315959077,"w":"3245615436","z":0,"actual":[0,6,10,18,28,40,42,52,60,66,78]}],"near":[{"r":634428515761,"t":274644379,"w":"3245453436","z":2,"actual":[0,6,10,18,28,36,40,46,52,60,66,78]},{"r":634428515761,"t":274644379,"w":"3245633436","z":1,"actual":[0,6,10,18,28,36,40,46,52,60,66,78]},{"r":750609051001,"t":324938983,"w":"3245615436","z":0,"actual":[0,6,10,18,28,36,40,42,52,60,66,78]}]},{"lo":500000000,"hi":2500000000,"wheel":2800733,"residues":275622,"candidates":2244337,"passed":250009,"hits":[{"r":1192487514181,"t":516228361,"w":"3623453436","z":0,"actual":[0,6,18,22,28,36,46,52,60,66,78]},{"r":1305771949291,"t":565269242,"w":"3245615436","z":0,"actual":[0,6,10,18,28,40,42,52,60,66,78]},{"r":1358396500501,"t":588050433,"w":"3623453436","z":0,"actual":[0,6,18,22,28,36,46,52,60,66,78]},{"r":1382355515581,"t":598422301,"w":"3245615436","z":0,"actual":[0,6,10,18,28,40,42,52,60,66,78]},{"r":1474203298531,"t":638183246,"w":"3623633436","z":2,"actual":[0,6,18,22,28,40,46,52,60,66,78]},{"r":1993437073591,"t":862959772,"w":"3623633436","z":2,"actual":[0,6,18,22,28,40,46,52,60,66,78]},{"r":3116248935301,"t":1349025513,"w":"3263633436","z":0,"actual":[0,6,10,22,28,40,46,52,60,66,78]},{"r":3816962542741,"t":1652364737,"w":"3623453436","z":0,"actual":[0,6,18,22,28,36,46,52,60,66,78]},{"r":4408436384161,"t":1908414019,"w":"3245615436","z":0,"actual":[0,6,10,18,28,40,42,52,60,66,78]}],"near":[{"r":1590554787631,"t":688551856,"w":"3245615436","z":0,"actual":[0,6,10,12,18,28,40,42,52,60,66,76,78]},{"r":2791597806961,"t":1208483899,"w":"3263453436","z":1,"actual":[0,6,10,22,28,36,42,46,52,60,66,78]},{"r":3248977451221,"t":1406483745,"w":"3263453436","z":1,"actual":[0,6,10,12,22,28,36,40,42,46,52,60,66,78]},{"r":3248977451221,"t":1406483745,"w":"3263615436","z":2,"actual":[0,6,10,12,22,28,36,40,42,46,52,60,66,78]},{"r":3248977451221,"t":1406483745,"w":"3263633436","z":0,"actual":[0,6,10,12,22,28,36,40,42,46,52,60,66,78]},{"r":3811153467931,"t":1649849986,"w":"3245453436","z":2,"actual":[0,6,10,18,28,36,46,52,60,66,76,78]},{"r":4638786257761,"t":2008132579,"w":"3245615436","z":0,"actual":[0,6,10,18,28,36,40,42,52,60,66,78]}]}]

## Exact replay

The period 13·17·19·23·29=2,800,733 is enumerated with one nine-bit mask per root phase; 275,622 phases survive at least one template. Additional filters through p=199 exactly exclude divisible required sites. Since the scan starts at r>2e11, no required site equals any sieving prime. Trial factors through1011 and a base-two strong probable-prime test only discard proven composites; all survivors of a full template receive exhaustive trial division on every site, including every even offset in the span. Thus no pseudoprime is counted in the output. All arithmetic outside modular exponentiation is exact integer Number arithmetic at this range; modular exponentiation uses BigInt. For a standalone replay use `const notify=console.log;` and call the function with [100000000,500000000] or [500000000,2500000000].

```js
const notify=console.log;
const scan=(async (lo,hi)=>{
const P=["3263","3245","3623"],S=["453436","615436","633436"],W=[];for(let a of P)for(let b of S){let w=a+b,x=+w[2]%3,y=+w[5]%3,z=(x-y+3)%3,o=[0];for(let c of w)o.push(o.at(-1)+2*+c);W.push({w,x,y,z,o})}
function isPrimeSmall(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true}
let primes=Array.from({length:1000},(_,i)=>i+13).filter(isPrimeSmall), masks=new Map();
for(let p of primes){let a=new Uint16Array(p);a.fill(511);for(let t=0;t<p;t++){let r=(271+2310*t)%p;for(let j=0;j<9;j++)if(W[j].o.some(o=>(r+o)%p===0))a[t]&=~(1<<j)}masks.set(p,a)}
const wheel=13*17*19*23*29;let residues=[],bits=[];for(let t=0;t<wheel;t++){let z=511;for(let p of [13,17,19,23,29])z&=masks.get(p)[t%p];if(z){residues.push(t);bits.push(z)}}
const later=primes.filter(p=>p>=31&&p<=199),laterMasks=later.map(p=>masks.get(p));
function mr(n){let N=BigInt(n),d=N-1n,r=0;while(!(d&1n)){d>>=1n;r++}let a=2n,x=1n;for(let k=d;k;k>>=1n){if(k&1n)x=x*a%N;a=a*a%N}if(x===1n||x===N-1n)return true;for(let j=1;j<r;j++){x=x*x%N;if(x===N-1n)return true}return false}
function exact(n){if(n%2===0)return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return n>1}
let hits=[],near=[],candidates=0,passed=0;
for(let base=Math.floor(lo/wheel)*wheel;base<hi;base+=wheel){
 for(let i=0;i<residues.length;i++){let t=base+residues[i];if(t<lo||t>=hi)continue;let z=bits[i];for(let j=0;j<later.length&&z;j++)z&=laterMasks[j][t%later[j]];if(!z)continue;candidates++;let r=271+2310*t;let cache=new Map();const likely=o=>{if(cache.has(o))return cache.get(o);let n=r+o,v=true;for(let p of primes){if(p<=199)continue;if(n%p===0){v=false;break}}if(v)v=mr(n);cache.set(o,v);return v};
 if(!likely(0)||!likely(78))continue;passed++;
 for(let j=0;j<9;j++)if((z>>j)&1){let w=W[j];if(!w.o.every(likely))continue;if(!w.o.every(o=>exact(r+o)))continue;let actual=[];for(let o=0;o<=78;o+=2)if(exact(r+o))actual.push(o);let h={r,t,w:w.w,z:w.z,actual};if(actual.join()==w.o.join()){hits.push(h);notify(h)}else near.push(h)}
 }
 if((Math.floor(base/wheel)&15)===0)notify({through:Math.min(hi,base+wheel),candidates,passed,hitCount:hits.length,nearCount:near.length});
}
return {lo,hi,wheel,residues:residues.length,candidates,passed,hits,near}
});
scan(100000000,500000000).then(console.log);
// scan(500000000,2500000000).then(console.log);
```

The distinction is the same as [Rule90 prime-carrier obstruction](https://github.com/eliottcassidy2000/math/blob/cb52855d3b4c46d4a3cf83edb9c21a4e8ae0ce77/research/littlewood-gilbreath-optimal-prime-carrier-rule90-obstruction.md): an extra prime alters the actual difference tape even when the marked sites are all prime. The observed finite blocks do not prove Gilbreath.
