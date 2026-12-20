# Repairing the actual cap-seven phase without exposing a new hole

At the genuine nine-run start 591,027,781,433, the wheel through 37 leaves exactly six named holes unguarded: **+6, +20, +24, +60, +74, +96**. Restrict every move to one prime residue and keep all marks safe. Then **84 of the 96 full guards are reachable without ever exposing any other hole**, and **12 are unreachable even with arbitrarily many moves and repeats**. For example the full guard with representative 27,168,231,863 is unreachable under this rule.

[Hardy's repair frontier](https://github.com/eliottcassidy2000/math/blob/aff78846db0b23e655db576a9950682807697048/research/hardy-gilbreath-cap-seven-actual-phase-repair-frontier.md) counts final changed residues. Here we constrain every intermediate tape. Requiring the named exposed set to decrease monotonically, not just to stay inside the initial six, makes **no difference** to reachability or the shortest distance for any endpoint. Both reachable sets have exactly 254,979 vertices; the monotone set is contained in the non-monotone set, so the whole sets are equal. The full-guard distance histogram is {"6":10,"7":21,"8":31,"9":18,"10":4,"null":12} (null denotes unreachable). This is not a comparison of actual prime occurrences: an uncovered address may still be composite due to a factor beyond the wheel.

Replay: append the following code to the [exact guard enumeration](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md). Breadth-first search tests each mark-safe replacement at each prime. The union of other rows determines the only holes the replacement must cover. The reachability claim allows repeated edits and does not rely on an assumption that a shortest path changes each prime only once.

~~~js
function lock(phases,r){
 const {marks,holes}=r,U=(1n<<BigInt(holes.length))-1n;
 const d=[...phases.values()].map(s=>s.map(([,a])=>a)),p=[...phases.values()][0].map(([p])=>p);
 const bank=p.map(q=>new Map(Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)])));
 const a=p.map(q=>Number(591027781433n%BigInt(q)));
 const key=a=>String.fromCharCode(...a),missing=a=>U&~a.reduce((v,u,j)=>v|bank[j].get(u),0n);
 const orig=missing(a);
 function run(monotone){
 const Q=[a],dist=new Map([[key(a),0]]);
 for(let i=0;i<Q.length;i++){
 const s=Q[i],M=s.map((v,j)=>bank[j].get(v)),allow=monotone?missing(s):orig;
 for(let j=0;j<p.length;j++){
 const left=(U&~allow)&~M.reduce((v,z,k)=>k===j?v:v|z,0n);
 for(const [v,m] of bank[j])if((left&~m)===0n&&v!==s[j]){
 const x=s.with(j,v),k=key(x);if(!dist.has(k)){dist.set(k,dist.get(key(s))+1);Q.push(x);}
 }}}
 const lengths=d.map(x=>dist.get(key(x))??null);
 return {states:Q.length,endpoints:lengths.filter(v=>v!==null).length,dead:[...phases.keys()].filter((_,i)=>lengths[i]===null).map(String),lengths};
 }
 return {original:holes.filter((_,i)=>orig>>BigInt(i)&1n),monotone:run(true),absolute:run(false)};
}
const result=lock(phases,r);
const {monotone,absolute}=result;
if(monotone.states!==254979||absolute.states!==254979
   ||monotone.endpoints!==84||absolute.endpoints!==84
   ||JSON.stringify(monotone.lengths)!==JSON.stringify(absolute.lengths))throw Error("census");
console.log(result);
~~~
