// Node.js: verify every comparison chart through width six.
const assert = require('node:assert/strict');
function canonical(n,mask,M,raw) {
  const signs=[], residues=[raw];
  let j=0;
  const rem=x=>((x%M)+M)%M;
  for(let w=n;w>1;--w) {
    const s=Array.from({length:w-1},()=>((mask >>> j++)&1)?1:-1);
    signs.push(s);
    const p=residues.at(-1);
    residues.push(s.map((v,i)=>rem(v*(p[i+1]-p[i]))));
  }
  let row=[1+rem(residues.at(-1)[0]-1)], rows=[row];
  for(let t=n-2;t>=0;--t) {
    const x=[0];
    for(let i=0;i<row.length;++i)x.push(x.at(-1)+signs[t][i]*row[i]);
    const lo=Math.min(...x);
    const offset=1-lo+rem(residues[t][0]-(1-lo));
    row=x.map(q=>q+offset); rows.push(row);
    assert(row.every((q,i)=>q>0 && rem(q)===residues[t][i]));
    assert(signs[t].every((s,i)=>s*(row[i+1]-row[i])===rows.at(-2)[i]));
  }
  return rows;
}
let A=[1], number=0;
for(let n=1;n<=6;n++) {
  const maxima=[0,0,0];
  for(let mask=0;mask<2**(n*(n-1)/2);++mask) {
    const inputs=[[1,Array(n).fill(0)],[3,Array(n).fill(0)],[3,Array.from({length:n},(_,i)=>(i*i+mask)%3)]];
    for(let k=0;k<inputs.length;++k){
      const [M,raw]=inputs[k], rows=canonical(n,mask,M,raw);
      const ceiling=Math.max(...rows.at(-1));
      maxima[k]=Math.max(maxima[k],ceiling);
      assert(ceiling<=M*A.at(-1));
      ++number;
    }
  }
  assert.equal(maxima[0],A.at(-1));
  assert.equal(maxima[1],3*A.at(-1));
  console.log(n,maxima);
  let v=1; A=[1,...A.slice().reverse().map(x=>v+=x)];
}
console.log(number,'chart-residue cases');
