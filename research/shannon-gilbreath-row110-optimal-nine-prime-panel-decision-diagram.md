# Nine prime tests certify the whole row-110 seed: an exact decision-diagram proof

This closes the finite coarse-seed problem using the [seven-additional-prime lower bound for two primitive excursions](https://github.com/eliottcassidy2000/math/blob/027bb7ce9222fa40cc6119c7029e9d313a98d2aa/research/heraclitus-gilbreath-row110-optimal-wheel-two-primitive-excursions.md), without any bound on the number of excursions. It strengthens the [18-prime exact coarse certificate](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) and the earlier [zero-query sparse 1223 panel](https://github.com/eliottcassidy2000/math/blob/94f96efa0865e38d67573dac67d691c97906625c/research/shannon-gilbreath-row110-zero-exact-reads-linked-wheel-1223.md).

With only the standard raw bands and parity of the first 262,144 half-gaps after prime 3, and starting prime 3, the following two panels both certify the *identical entire row 110*, all earlier rooted wall tests, and fully binary row 112. Neither internal nor terminal prime positions, nor any exact raw magnitudes, are supplied. Every compatible wheel path is included, with no excursion count or primitive spacing restriction.

1. **Nine tests**: {3,5,13,43,47,67,761,1223,1409}.
2. **Ten tests with sharp maximum prime 1223**: {3,5,7,13,17,47,67,71,761,1223}.

The first panel is minimum in cardinality among panels that contain 3 and 5: the seven disjoint rejection lists from Heraclitus are necessary even for the unrestricted seed, as those single-excursion false tapes are a subset of the alternatives. Among nine-test panels containing 3 and 5, 1409 is the least possible largest prime by that same exhaustive seven-list lower bound. The second panel uses only one more prime and attains the **absolute sharp largest modulus** 1223 (the false midpoint 3,117,427=1223*2549 needs a divisor at least 1223). Among panels containing 3 and 5 and with maximum prime 1223, ten tests are minimum: the necessary seven-additional-prime panels cannot have largest prime below 1409. No claim that nine is the unconditional cardinality minimum if the base tests 3 and 5 can also be removed.

## Exact multiway decision diagram on the linked wheel

Use the layered position graph implicit in [Weil's wheel prefix](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md). Forward and backward reachability enumerate the exact feasible state at each position. A singleton layer is a separator: viable full paths are precisely the concatenations of one allowed subpath per intervening block. The terminal layer is a singleton in each panel, as a conclusion, not an observation. Each ambiguous block becomes a finite multiway independent variable representing its actual subpath, not separate gap heights.

Represent each raw gap as a function of its block variable, or a constant if forced. Encode functions as ordered multiway decision diagrams: terminals are numerical heights, and a node is (variable, vector of child function IDs indexed by that variable's choices). Eliminate a node if all children are identical; share equal remaining nodes via their variable and child IDs. This gives an exact representation of a function on the Cartesian product of the wheel blocks.

To compute an absolute difference of two functions, apply it recursively on their common variables: if both terminals, take their absolute difference. Otherwise expand the smaller variable appearing at either root, taking the corresponding child of that function and retaining the other function if its root is later. Memoize by the unordered pair of input function IDs. Since each branch fixes a legal *common* variable choice, this computes exact pointwise absolute difference. If an output reduces to a terminal, every wheel path gives that same integer. No interval relaxation, independence of gap entries within blocks, or restriction on which primitive excursions can meet is used.

Compute each entire row by this exact operation. At every row the maximum attainable value at its leading normalized cell is <=1, checked by recursively taking the maximum at the diagram's branches. At row110 all nodes are terminals; by row112 all their values are 0 or1. The reference actual tape is one compatible path, so the common row necessarily equals its row110 and has its caps (2,1).

## Measured exact results

| panel size | independent ambiguous blocks | raw nonconstant cells | row30 | row60 | row90 | row100 | row110 | max height row112 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|9|26110|69348|16880|1139|72|19|0|1|
|10|20306|48426|12484|818|67|17|0|1|

The nine-test run constructs 1,669,404 canonical IDs (including 256 terminal slots) and 5,641,717 memoized nonterminal operations across the entire fold. The ten-test run constructs 973,901 IDs and 3,442,577 such operations. In contrast, a direct primitive-group enumeration overshoots 50,000 choices in one early group on either panel. The decision diagram preserves the exact joint relationship and permits coalescence within or across overlapping cones instead of enumerating their entire Cartesian product.

## Replay

The fixture generates the supplied coarse bands. The certifying function uses only their lower/upper values and starting position, not actual raw values. Run the two panels separately if memory is limited.

```js
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}


function addWheel(Q,D=110){
 const {raw,lo,hi}=fixture(),N=raw.length,M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 const nodes=Array.from({length:256},()=>null),map=new Map(),arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3000000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0;
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);if(t===D||t%30===0)notify([Q.length,t,non,nodes.length,pairs,max]);}
 if(t===D+2)break;memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,blocks:blocks.length,stats,first:blocks[0].a,nodes:nodes.length,pairs};
}

const panels=[[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223]];
for(let Q of panels){let v=addWheel(Q);const s=v.stats.find(x=>x[0]===110),t=v.stats.find(x=>x[0]===112);if(s[1]!==0||s[4]!==2||t[1]!==0||t[4]!==1)throw Error(JSON.stringify(v));console.log(v)}
```

## Structural dictionary

This is a literal exact local-global compression. The [unordered overlapping fold-tree rigidity](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md) retains all leaf information, whereas this diagram intentionally quotients by the *numeric function on compatible choices*, stronger for certifying a fixed seed. The [tournament contact code](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/tournament-two-arc-selector-toothpick-contact-code.md) distinguishes actual contacts from full geometric cones; this method contracts inactive variables even when their full cones overlap. The [guarded Zeckendorf carry](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) similarly keeps named shared choices through a cut; here the singleton wheel layer is the exact guard. These analogies do not establish the same theorem in other models.

This settles the finite row-110 seed acquisition with nine tests under the stipulated observations. Infinite prime-wall renewal remains open.
