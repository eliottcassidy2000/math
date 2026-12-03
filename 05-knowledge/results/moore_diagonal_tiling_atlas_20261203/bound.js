
const f=n=>{let v=1n;for(let i=1n;i<=n;i++)v*=i;return v;};
const aut57=3250n*57n*f(56n)**2n;
if(f(3250n)**115n <= (aut57*10n**4521n)**115n * f(115n)**3251n)throw Error("degree 57 bound");
if(f(50n)**15n <= (252000n*10n**17n)**15n * f(15n)**51n)throw Error("degree 7 bound");
console.log("exact lower bound comparisons pass");
