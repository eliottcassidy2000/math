// Run with node. Certificate: exact 7 adaptive trits for recovering a ghost column under one lie.
// Coordinate semantics: (a1,y1,a2,y2,a3,y3) in S³, S={(0,0),(1,0),(1,1),(1,2)}.
// Any strategy of depth d has 1+2d distinct transcripts per state
// (no lie, or the location and nonzero additive error of the unique lie).
// Thus 64*(1+2d)<=3**d; d=6 fails (832>729), so seven is optimal.
// A fixed linear bank must be a ternary linear [d,6,>=3] code because S³-S³=F3^6.
// Eight fixed reads fail by the Hamming packing bound on all 729 codewords.
// Nine fixed reads suffice: a rank-three parity-check matrix on nine distinct
// projective points, with the last three columns the standard basis.
//
// Upper certificate: first four reads are the noiseless proof's adaptive tree.
// The next three reads form the listed bank indexed by the reported four-trit
// prefix, whether or not that prefix has a noiseless realization. Each integer
// packs a six-coordinate report in little-endian ternary. Replay all error placements.
const encoded="1,90,100;1,333,424;12,270,390;34,343,441;1,252,343;4,117,145;1,262,414;34,262,360;1,3,4;1,90,103;4,333,427;3,270,379;27,324,432;4,252,346;3,108,136;4,262,414;27,243,351;1,3,81;1,118,210;28,345,469;1,270,382;27,324,432;19,271,394;3,108,136;28,252,478;27,243,351;1,9,84;1,108,154;28,324,441;16,270,381;28,327,442;10,270,379;4,108,154;27,243,604;27,246,685;1,3,4;1,81,90;9,324,406;12,271,379;36,325,439;1,324,424;3,127,154;1,243,424;27,244,376;1,3,9;3,127,136;27,327,451;1,3,81;1,3,81;12,270,301;1,3,4;27,246,451;1,3,4;1,3,4;1,127,136;28,324,451;13,271,462;28,327,451;10,270,379;4,127,138;27,243,613;27,246,694;1,3,4;3,108,154;27,327,442;1,3,81;1,3,81;21,270,301;1,3,4;27,246,442;1,3,4;1,3,4;1,81,90;9,324,406;12,270,379;36,325,439;1,324,424;3,127,154;1,243,424;27,244,376;1,3,9";
const table=encoded.split(";").map(r=>r.split(",").map(x=>Array.from({length:6},(_,i)=>Math.floor(Number(x)/3**i)%3)));
if(table.length!==81||table.some(b=>b.length!==3))throw Error("bank shape");
const S=[[0,0],[1,0],[1,1],[1,2]], X=S.flatMap(a=>S.flatMap(b=>S.map(c=>[...a,...b,...c])));
const dot=(q,x)=>q.reduce((s,a,k)=>s+a*x[k],0)%3;
function query(t){
 if(!t.length)return [0,1,0,1,0,0];
 if(t.length===1)return t[0]===0?[1,1,2,0,0,0]:[0,1,0,0,0,0];
 const [s,r,v]=t;
 const e=s===0?(r===0?[1,0,0,0]:[0,r,0,0]):r===0?[1,0,0,0]:r===s?[0,0,1,0]:[0,0,0,0];
 return t.length===2?[...e,0,1]:v===0?[...e,1,0]:v===1?[...e.map(a=>2*a%3),1,0]:[...e,0,0];
}
const T=new Map();
for(const [i,x] of X.entries())for(let f=-1;f<7;f++)for(const d of f<0?[0]:[1,2]){
 const t=[];
 for(let k=0;k<7;k++){
  const q=k<4?query(t):table[t.slice(0,4).reduce((a,b)=>3*a+b,0)][k-4];
  t.push((dot(q,x)+(f===k?d:0))%3);
 }
 const key=t.join("");if(T.has(key))throw Error(`duplicate transcript ${key}: states ${i}, ${T.get(key)}`);
 T.set(key,i);
}
if(T.size!==960)throw Error("transcript count");
console.log("960 distinct transcripts; exact four-plus-three adaptive bank.");
