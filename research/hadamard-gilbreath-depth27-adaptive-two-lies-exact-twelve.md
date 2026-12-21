# Twelve adaptive physical reads are optimal for two lies on the five-bit prime fibre

[Littlewood's actual depth-27 fibres](https://github.com/eliottcassidy2000/math/blob/10edcf867b088f2ff56e52f3e718b6ddc7a33af7/research/littlewood-gilbreath-depth27-chord-realization-nine-read-repair.md) realize all 32 possible five-bit messages. The [Fano-plane obstruction](https://github.com/eliottcassidy2000/math/blob/d5a4856f3ee58cfdea2672b0b110d8f7ab9b9a1f/research/littlewood-gilbreath-depth27-mixed-fault-and-two-lie-banks.md) requires thirteen fixed linear reports for two lies. The adaptive optimum is **twelve**, using only the eighteen physical cells in the first seven positions at depth 27 and the two subsequent triangular rows. No cell reread is allowed.

Eleven queries are impossible even with arbitrary adaptive binary questions: pad the tree to eleven, and each candidate then generates 1+11+55 transcripts from all lie subsets of size at most two, distinct by the first different lie location. Since 32·67>2048, two candidates collide.

The exact strategy below works in translated coordinates: subtract the known bit of a chosen representative for each queried cell. The coefficients of the 18 physical cells are the row [1,2,4,8,16,19,21] followed by its first two XOR rows. States list three disjoint candidate masks according to exactly 0,1,2 mismatches. For a candidate with e remaining lies, count all answer strings consistent with e lies in the remaining budget; use the sum of these volumes as an exact pruning bound. Try queries in increasing order of their larger branch volume. Each chosen query is backed by both successful subtrees. Verification then replays all 32 messages times 79 physical lie-position sets. The tree has worst-case length 12.

```js
function parity(v){v^=v>>4;v^=v>>2;v^=v>>1;return v&1}
function pop(v){v-=v>>>1&0x55555555;v=(v&0x33333333)+(v>>>2&0x33333333);return (((v+(v>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
const rows=[[1,2,4,8,16,19,21]];
for(let i=1;i<=2;i++)rows.push(rows[i-1].slice(1).map((v,j)=>v^rows[i-1][j]));
const masks=rows.flat().map(v=>{let m=0;for(let w=0;w<32;w++)m|=parity(v&w)<<w;return m});
const S0=(1<<18)-1, good=new Map, no=new Set;
function weight(a,b,c,q){return (1+q*(q+1)/2)*pop(a)+(q+1)*pop(b)+pop(c)}
function step(a,b,c,x){return [a&x,(a&~x)|(b&x),(b&~x)|(c&x)]}
function solve(a,b,c,S,q){
 if(pop(a|b|c)<2)return true;
 if(!q||weight(a,b,c,q)>2**q)return false;
 let key=[a,b,c,S,q].join(",");if(good.has(key))return true;if(no.has(key))return false;
 let list=[],used=new Set;
 for(let T=S;T;T&=T-1){
  let i=31-Math.clz32(T&-T),v=masks[i];
  if(used.has(v))continue;used.add(v);
  let L=step(a,b,c,~v),R=step(a,b,c,v),u=weight(...L,q-1),w=weight(...R,q-1);
  if(Math.max(u,w)>2**(q-1))continue;
  list.push([Math.max(u,w),i,u>w?L:R,u>w?R:L]);
 }
 list.sort((x,y)=>x[0]-y[0]);
 for(const [_,i,L,R] of list){let T=S^(1<<i);if(solve(...L,T,q-1)&&solve(...R,T,q-1)){good.set(key,i);return true}}
 no.add(key);return false;
}
if(!solve(-1,0,0,S0,12))throw Error("no tree");
const faultSets=[0];for(let i=0;i<12;i++){faultSets.push(1<<i);for(let j=0;j<i;j++)faultSets.push((1<<i)|(1<<j))}
let checks=0,peak=0;
for(let w=0;w<32;w++)for(const F of faultSets){
 let a=-1,b=0,c=0,S=S0,q=12;
 while(pop(a|b|c)>1){
  let i=good.get([a,b,c,S,q].join(","));
  if(i===undefined||!(S>>i&1)||q===0)throw Error("invalid query");
  let bit=((masks[i]>>>w)&1)^((F>>(12-q))&1);
  [a,b,c]=step(a,b,c,bit?masks[i]:~masks[i]);S^=1<<i;q--;
 }
 if((a|b|c)!==(1<<w))throw Error("wrong decoding");
 checks++;peak=Math.max(peak,12-q);
}
if(checks!==2528||peak!==12)throw Error("replay totals");
console.log({checks,peak});
```

This proof distinguishes fixed and adaptive decoding for actual prime inputs. It reconstructs five parity bits, not the integer heights nor the leading Gilbreath wall.
