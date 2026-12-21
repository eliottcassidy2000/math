# An incoming history switch turns the primitive five into a ten-way register

The original [four reset histories](https://github.com/eliottcassidy2000/math/blob/4c7f6ff9ceea95ebb673a12a44d43ae841438eef/research/euler-wheel1155-five-way-history-common-lift-classification.md) were chosen and held fixed at each [legal carrier site](https://github.com/eliottcassidy2000/math/blob/1e8501e73caca333f767dcaa9d72f3c7300737d3/research/cauchy-gilbreath-four-reset-histories-exact-limiting-gain.md). Two have the same future observation but different incoming physical starts. There is an exact way to align the two starts and make **the history itself switch without changing the observation**.

At root 958 mod 1155 prepend the common four gaps `2163`, reaching 982 with marked difference state (3,3,2,2). Choose either nine-gap bridge
```
849291324     269493324
```
The first five gaps align the two paths; the last four are 1324 and 3324. Both reach the core at physical residue 1066. Then independently choose one of the five known words:
```
3534351513212  3534353313212  5312313353432  5334351513212  5334353313212
```
Every one of the **ten** continuations gives the complete fourth-row label `2111114050010000122101` and ends at 1142 with terminal register (2,1,0,0). The largest half-gap is 9. The 35-point common envelope includes the initial history and has full diameter 184. It is admissible at every prime: the direct test goes through 31, and any larger prime has more residue classes than sites.

In the cap-nine model with these two history suffixes, no padding of length one through four works, whereas length five gives 19 marked choices including 10 with an all-prime common envelope. This is a shortest equal-count padding result for the named suffixes and alphabet, not a classification of all ten-way gadgets.

The envelope has one admissible phase at each of 13,17,19; after adding 23 there are two CRT sites per period above the base phase, after 29 there are eight, and after 31 there are sixteen. Thus doubling the local alphabet costs physical support and loses density compared with independent choice of a single reset history. Sites in this particular residue class are sufficiently separated (184 < 1155); a carrier at the larger of cap 9 and the wheel's largest reduced-residue gap can connect the entire sequence of them. The fixed common four-gap history overwrites connector state, and the ten variants exit with one common full state. None of this puts different branch tapes at the same consecutive-prime root.

## Reproduction

```js
const X=(()=>{
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"],ok=x=>[3,5,7,11].every(p=>x%p),prime=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59];
function f(E,w){let a=[],d=E;for(let x of [...w].map(Number)){let b=[x];for(let y of d){x=Math.abs(x-y);b.push(x);}if(b.length===5)a.push(b.pop());d=b;}return [a.join(""),d.join()];}
function sites(s,w){return [s,...[...w].map(x=>s+=2*+x)]}
function words(p,k){let out=new Map();function visit(p,h){if(h.length<k){for(let g=1;g<=9;g++)if(ok(p-2*g))visit(p-2*g,g+h);return;}let a=out.get(p)??[];a.push(h);out.set(p,a);}visit(p,"");return out;}
const census=[];
for(let k=1;k<=5;k++){
 let AA=words(1046,k),BB=words(1042,k),V=[],tested=0;
 for(let [s,L] of AA)if(BB.has(s)){
 let initial=words(s,4);
 for(let [p,I] of initial)for(let h of I){let E=f([],h)[1].split(",").map(Number);
 for(let a of L)for(let b of BB.get(s)){let A=a+"1324",B=b+"3324";
 tested++;let o=f(E,A),q=f(E,B);if(o[0]!==q[0])continue;
 let OUT=[];for(let x of [A,B])for(let y of W)OUT.push(f(E,x+y));if(new Set(OUT.map(x=>x.join())).size!==1)continue;
 let U=[...new Set([A,B].flatMap(a=>W.flatMap(w=>sites(p,h+a+w))))];let bad=prime.filter(k=>new Set(U.map(x=>x%k)).size===k);V.push({p,s,h,A,B,E,row:OUT[0],n:U.length,bad,k});
 }
 }}
 census.push({k,tested,n:V.length,adm:V.filter(x=>!x.bad.length).length,short:V.slice(0,3),first:V.find(x=>!x.bad.length)});
 if(V.some(x=>!x.bad.length))break;
}
return census;
})();
if(X.length!==5||X.slice(0,4).some(a=>a.n)||X[4].n!==19||X[4].adm!==10)throw Error("census");
const a=X[4].first;
if(a.h!=="2163"||a.A!=="849291324"||a.B!=="269493324"||a.n!==35||a.row.join()!=="2111114050010000122101,2,1,0,0")throw Error("literal witness");
console.log(X);
```
