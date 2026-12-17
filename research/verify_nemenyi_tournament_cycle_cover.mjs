// Node.js; check the minimum all-arc-covered bank for three independent periods.
// Directed-triangle boundary rank mod 2 is a lower bound for the real rank.
for (let n=3; n<=7; n++) {
  const E=[], idx=Array.from({length:n}, ()=>[]);
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) {idx[i][j]=E.length; E.push([i,j]);}
  const masks=[];
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) for(let k=j+1;k<n;k++) {
    const a=1<<idx[i][j], b=1<<idx[j][k], c=1<<idx[i][k];
    masks.push([a|b|c,a|b,c]);
  }
  let count=0,best=-1,example=null;
  for(let m=0;m<1<<E.length;m++) {
    const rows=[]; let cover=0;
    for(const [a,b,c] of masks) if((m&a)===b||(m&a)===c) {cover|=a; rows.push(a);}
    if(cover!==(1<<E.length)-1) continue;
    ++count; const pivot=[]; let rank=0;
    for(let w of rows) while(w) {
      const k=31-Math.clz32(w);
      if(pivot[k]) w^=pivot[k]; else {pivot[k]=w; ++rank; break;}
    }
    const defect=E.length-n+1-rank;
    if(defect>best) {best=defect; example=m;}
  }
  console.log({n,count,best,example});
}
// Counts 2,0,64,1680,110048. Maxima 0,absent,2,2,6.
// Independent integral witness of six free periods at n=7:
// C3(C3(C3,1,1),1,1), by the free-product argument in
// nemenyi-pentagon-tournament-cycle-cover-and-hidden-periods.md.
// This strengthens the hypothesis of the peer's 5-vertex example: now
// every arc, not just every vertex, has to appear in a tested triangle.
// Peer note:
// https://github.com/eliottcassidy2000/abstract-structures/blob/0bdcc946bd8a31d6d536b876e4479320968b6d32/research/nemenyi-three-periods-minimal-five-vertex-tournament.md
