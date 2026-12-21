// Cap-eight 57-gap extremizer: adjacency guard cutoff in [101,127].
// Exact refinement of Hardy's [97,131] bracket:
// https://github.com/eliottcassidy2000/math/blob/3925c260633a19405bc33720baf50eeb89fd99cb/research/hardy-gilbreath-cap8-witness-adjacency-guard-bracket.md
// For the exclusion, branch on the unguarded site with the fewest choices.
// Used prime set plus remaining holes determine all future possibilities.
// At some nodes, summing each remaining prime's *maximum* possible hit
// count is smaller than the number of holes, proving that branch dead.
// Cutoff 97 exhausts 764,449 nodes. The explicit 127 phase is separate.
// This is a guard design, not a claim of an actual prime occurrence.
undefined
const w="566678787876654566765432345676654566787876654543323456787",A=[0];
for(const h of w) A.push(A.at(-1)+Number(h));
const H=Array.from({length:319},(_,i)=>i).filter(i=>!A.includes(i));
const G=[[3,1],[5,4],[7,6],[11,7],[13,7],[17,3],[19,8],[23,1],[29,18],[31,15],[37,21],[41,2],[43,35],[47,16],[53,4],[59,50],[61,12],[67,66],[71,32],[73,29],[79,54],[83,56],[89,35],[97,26],[101,86],[103,36],[107,73],[109,79],[113,42],[127,80]];
if(A.length!==58||A.at(-1)!==318||H.length!==261||
new Set(G.map(x=>x[0])).size!==G.length||G.some(([p,r])=>A.some(a=>a%p===r))||
!H.every(h=>G.some(([p,r])=>h%p===r)))throw Error("bad upper witness");
console.log("127 phase verified");
const r=test(97,1000000);
if(r.yes||r.halt||r.nodes!==764449)throw Error("bad exclusion");
console.log(r);
