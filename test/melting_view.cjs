const fs=require('fs'),vm=require('vm'),assert=require('node:assert')
const html=fs.readFileSync(process.argv[2],'utf8')
const labels=Array.from({length:4},()=>({}))
let count=0
const canvases=labels.map(()=>({getContext:()=>({
  createImageData:(w,h)=>({data:new Uint8ClampedArray(4*w*h)}),
  putImageData:im=>{assert(im.data.some(v=>v>0));count++}
})}))
const dom={input:{},output:{},button:{},'#difference':{}}
const document={querySelector:k=>dom[k],querySelectorAll:k=>k==='canvas'?canvases:labels}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+
';for(let i=0;i<steps.length;i++){t.value=i;draw()}',{atob,document})
assert.strictEqual(count,4*(dom.input.max+2))
console.log(count,labels.map(x=>x.textContent))
