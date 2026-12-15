const fs=require('fs'),vm=require('vm'),assert=require('node:assert')
const html=fs.readFileSync(process.argv[2],'utf8')
const labels={'#t':{},select:{selectedIndex:0},button:{},'#step':{},'#speed':{},strong:{}}
let count=0
const groups={'.row':[0,1].map(()=>({querySelector:()=>({style:{}})})),span:[{},{}],
 canvas:[0,1,2].map(()=>({getContext:()=>({
 createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),
 putImageData:im=>{assert(im.data.some(v=>v>0));count++}
 })}))}
const document={querySelector:k=>labels[k],querySelectorAll:k=>groups[k]}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+
 ';for(let i=0;i<steps.length;i++){t.value=i;for(let j=0;j<3;j++){f.selectedIndex=j;draw()}}',{atob,document})
assert.equal(count,(labels['#t'].max+1)*9+3)
assert(!labels['#speed'].textContent.includes('NaN'))
console.log(labels['#speed'].textContent,count)
