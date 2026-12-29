from pathlib import Path
import re,json,zipfile
root=Path(__file__).parent
assets=root/'dist'/'assets'
js=next(assets.glob('index-*.js')).read_text()
css=next(assets.glob('index-*.css')).read_text()
worker=next(assets.glob('worker-*.js')).read_text()
pattern=r'new Worker\(new URL\("/assets/worker-[^" ]+",import.meta.url\),\{type:"module"\}\)'
js,count=re.subn(pattern,'new Worker(window.__dopamineWorkerURL)',js)
assert count==1, 'Unexpected Vite worker emission'
# File-opened portable apps share configurations by export, not a VM file URL.
js=js.replace('location.origin+location.pathname+"#"', 'location.href.split("#")[0]+"#"')
bootstrap='window.__dopamineWorkerURL=URL.createObjectURL(new Blob(['+json.dumps(worker)+'],{type:"text/javascript"}));'
escape=lambda s:s.replace('</script','<\\/script')
html='<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Dopamine Rust · Portable model</title><style>'+css+'</style></head><body><div id="root"></div><script>'+escape(bootstrap)+'</script><script type="module">'+escape(js)+'</script></body></html>'
(root/'dopamine-lab.html').write_text(html)
with zipfile.ZipFile(root/'dopamine-lab-source.zip','w',zipfile.ZIP_DEFLATED) as z:
 for folder in ['src','vendor','scripts']:
  for p in (root/folder).rglob('*'):
   if p.is_file(): z.write(p,'dopamine-lab/'+str(p.relative_to(root)))
 for name in ['package.json','package-lock.json','index.html','README.md','test-results.txt','make-portable.py','make-spines.py','.gitignore']:
  z.write(root/name,'dopamine-lab/'+name)
print('Portable HTML:',len(html),'characters. Source archive:',(root/'dopamine-lab-source.zip').stat().st_size,'bytes')
