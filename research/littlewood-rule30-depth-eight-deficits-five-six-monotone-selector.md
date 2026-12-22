# Rule 30 depth eight admits deficits five, six, and seven: a monotone selector search

Extends [Cauchy's two-color selector](https://github.com/eliottcassidy2000/math/blob/7f661bf800f9fe653e742d08ab69df86395fabaf/research/cauchy-rule30-defect-selector-depth-seven-all-shortest-words.md), [Weil's deficit-three witness and permanent deficit-four hole](https://github.com/eliottcassidy2000/math/blob/817485ef046ff5d00036e3965efde2dfb30b9ece/research/weil-rule30-deficit-four-permanent-hole-and-depth-eight-three.md). At depth eight, deficit five has exact first width **50**, deficit six exact first width **49**, deficit seven exact first width **45**, and deficit eleven is attained at width 69 (not proved first). In the same initialized zero-wall model these are literal:

```
D=5: 10000011111001100010101100100000010000011100010011
D=6: 1111101110010001010001010010011001000011100010011
D=7: 001111011110000000100110001010000011100010011
D=11: 100000000000000000000010010111011111000111101100101010000011100010011
```

Each has the first seven layer sizes 4,16,64,256,1024,4096,16384. The four final-depth branch sizes are (16384,16384,16384−D,16384) for D=5,6,11; for D=7 they are (16377,16384,16384,16384). Independent inverse and forward replay checks all 262115 distinct physical prehistories. Thus the stable small holes cannot form an initial gap interval. Deficits 5, 6 and 7 are not excluded at depth eight; higher-depth persistence has not been proved here.

## Dominance of support pairs, including the shortest-path condition

For each initial selector of total defect mass D, retain the two image supports R (reject) and A (accept). If R and A intersect, discard the candidate forever. A legal word finishes with A={0}, 0 not in R. Cauchy's exact language union forgets multiplicity after selecting the initial mass.

The new reduction is a partial order: for equal R, if A'⊆A, every continuation accepting (R,A) also accepts (R,A'). This follows directly from deterministic images preserving inclusion; A' is nonempty, all its images finish at 0 if A does, and same R stays nonzero and disjoint. Both states originate in valid selectors of exactly D, so existence of the corresponding accepted word certifies the same deficit, even when the initial selectors differ. No assertion about counting all words after this pruning is made.

During BFS, retain an antichain of minimal A for each R. A new state dominated by an earlier/same-depth state can be discarded without missing a shortest word. When the new A is smaller than an old A, remove the old from the antichain for FUTURE dominance checks, but do not skip expanding that old queued state if its depth is less than the new one's depth. That last distinction is needed to certify "first width" rather than mere reachability. Same-depth supersets may be marked dead; equal-depth replacement preserves acceptance and length. The queue remains BFS by depth, and inductively every discarded state's future acceptance has a representative with no longer prefix.

For D=5, the 492 initial selectors produce 231719 discovered states by the first accepting width50 (head231635, 16108 same-depth supersets skipped, 88198 cross-color pruned edges). D=6, 1213 initial selectors, width49 after 273926 discovered states (head273876,16976 dead,107204 cross-color prunes). These counts are algorithm-specific, not intrinsic language invariants. D=7, 2952 initial selectors, width45 after 182015 discovered states (head181965,15728 dead,75638 cross-color prunes). The cap-mass method with limit700000 did not finish D5 or D6; the antichain method did. D11 was found by capped-mass search, 259080 states, but not claimed shortest here.

## Exact replay of dominance BFS and literal prehistories
```js
function init(k){let N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),I=new Uint32Array(N),T=[new Uint32Array(N),new Uint32Array(N)];for(let u=0;u<N;u++){let bits=[],s=0;for(let j=0;j<k;j++){let a=(u>>(2*j))&3,seq=[a&1,a>>1];for(let b of bits){a=G(b,a);seq.push(a>>1);}bits=seq;s|=a<<(2*j);}I[s]++;for(let y=0;y<2;y++){let a=y,t=0;for(let j=0;j<k;j++){let b=G(a,(u>>(2*j))&3);t|=b<<(2*j);a=b>>1;}T[y][u]=t;}}return {I,T,N}}
function search(B,D,lim){let {I,T,N}=B,U=[],sm=[];for(let i=0;i<N;i++)if(I[i]){U.push(i);if(I[i]<=D)sm.push([i,I[i]])}
let init=[];function sel(i,d,m){if(!d){init.push(m.slice());return}for(;i<sm.length;i++)if(sm[i][1]<=d){m.push(sm[i][0]);sel(i+1,d-sm[i][1],m);m.pop()}}sel(0,D,[]);
const key=a=>String.fromCharCode(...a),sub=(a,b)=>{if(a.length>b.length)return false;let j=0;for(let x of a){while(j<b.length&&b[j]<x)j++;if(b[j]!==x)return false;j++}return true};
let groups=new Map(),S=[],dead=0,pr=0,seen=new Uint8Array(N);
function add(r,u,p,y,d){let z=key(r),arr=groups.get(z)||[];for(let a of arr)if(sub(S[a].u,u))return;
 let idx=S.length;arr=arr.filter(a=>{if(!sub(u,S[a].u))return true;if(d<=S[a].d)S[a].dead=true;return false});
 arr.push(idx);groups.set(z,arr);S.push({r,u,p,y,d})}
for(const r of init)add(r,U.filter(x=>!r.includes(x)),-1,0,0);
for(let head=0;head<S.length;head++){const a=S[head];if(a.dead){dead++;continue}
 for(let y=0;y<2;y++){let r=[...new Set(a.r.map(x=>T[y][x]))].sort((a,b)=>a-b),u=[],ok=true;
 for(let x of a.u){let b=T[y][x];if(r.includes(b)){ok=false;break}if(!seen[b]){seen[b]=1;u.push(b)}}
 for(let b of u)seen[b]=0;if(!ok){pr++;continue}
 if(u.length===1&&u[0]===0){let w=[y];for(let j=head;S[j].p>=0;j=S[j].p)w.push(S[j].y);
 return {D,hit:true,w:w.reverse().join(""),depth:a.d+1,n:S.length,head,dead,pr,selectors:init.length}}
 u.sort((a,b)=>a-b);add(r,u,head,y,a.d+1)}
 if(S.length>=lim)return {D,cutoff:true,n:S.length,head,dead,pr,selectors:init.length};
}return {D,hit:false,n:S.length,dead,pr,selectors:init.length}}
let B=init(8);
for(let [D,w,n] of [[5,50,231719],[6,49,273926],[7,45,182015]]){let x=search(B,D,500000);
 if(!x.hit||x.depth!==w||x.n!==n)throw Error("BFS");}
const words=[{"D":5,"w":"10000011111001100010101100100000010000011100010011"},{"D":6,"w":"1111101110010001010001010010011001000011100010011"},{"D":11,"w":"100000000000000000000010010111011111000111101100101010000011100010011"},{"D":7,"w":"001111011110000000100110001010000011100010011"}];
function pre(s){let out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){let x=[a,b];for(let i=0;i<s.length;i++)x.push(Number(s[i])^(x[i]|x[i+1]));if(x.at(-2)===0&&x.at(-1)===0)out.push(x.slice(0,s.length).join(""))}return out}
for(let o of words){let layer=[o.w],sizes=[1];for(let j=0;j<8;j++){layer=layer.flatMap(pre);sizes.push(layer.length)}
 let mask=(1n<<BigInt(o.w.length))-1n;for(let x of layer){let z=BigInt("0b"+x);for(let j=0;j<8;j++)z=((z<<2n)^(z|(z<<1n)))&mask;if(z!==BigInt("0b"+o.w))throw Error("forward")}
 if(layer.length!==65536-o.D||new Set(layer).size!==layer.length||sizes.slice(0,8).join()!=="1,4,16,64,256,1024,4096,16384")throw Error("count");
}
```

## Three historical routes
- [July THM-2171 radix quotient-order pumping](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/01-canon/theorems/THM-2171-radix-quotient-order-pumping.md) isolates a finite marked sidecar that permits pumping while preserving strict order. Here inclusion is a one-way language implication rather than an equality, and depth must be retained for shortest-word proof.
- [Monotone frontier three-deadline rank tails](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/research/monotone-frontier-three-deadline-rank-tails.md) uses order-preserving maps and separately prices which deadline is preserved. The support-antichain argument likewise distinguishes mere existence from a minimal deadline.
- [November return-channel error transport](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/05-knowledge/results/return_channels_20261103/THEORY.md) permits common suffix transport of marked differences without equating physical graphs. Here the rejected set stays named while the accepted side can shrink.

Possible extension: allow inclusion in BOTH support coordinates (not only equal reject set); any continuation accepting the larger pair accepts the smaller. Retain depth as a third Pareto coordinate. This is an exact existential/shortest-word search, not a counting-language congruence or a central-column Rule 30 theorem.
