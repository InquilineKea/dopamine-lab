// The one place the simulation worker is constructed (make-portable.py rewrites this call).
export const spawn=()=>new Worker(new URL('./worker.js',import.meta.url),{type:'module'});
