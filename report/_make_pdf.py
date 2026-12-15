import markdown, os, asyncio
from playwright.async_api import async_playwright
from pypdf import PdfReader

async def main():
    md_text = open('report.md', encoding='utf-8').read()
    html_body = markdown.markdown(md_text, extensions=['tables'])
    css = """
body { font-family: sans-serif; font-size: 10.5pt; line-height: 1.5; color: #222; }
h1 { font-size: 16pt; margin-top: 0.5cm; }
h2 { font-size: 13pt; margin-top: 0.6cm; border-bottom: 1px solid #888; padding-bottom: 2pt; }
h3 { font-size: 11pt; margin-top: 0.4cm; }
table { border-collapse: collapse; width: 100%; margin: 0.3cm 0; font-size: 9pt; }
th, td { border: 1px solid #999; padding: 4pt 5pt; text-align: left; vertical-align: top; }
th { background: #eee; }
img { max-width: 100%; height: auto; margin: 4pt 0; }
pre { background: #f5f5f5; padding: 6pt; font-size: 8.5pt; border: 1px solid #ccc; }
code { font-size: 9pt; }
blockquote { border-left: 3px solid #999; padding-left: 8pt; color: #555; margin: 4pt 0; }
"""
    html = '<!DOCTYPE html><html><head><meta charset="utf-8"><style>' + css + '</style></head><body>' + html_body + '</body></html>'
    
    base = os.path.abspath('.')
    html_path = os.path.join(base, '_report_tmp.html')
    with open(html_path, 'w', encoding='utf-8') as f:
        f.write(html)
    print('HTML written:', len(html), 'chars, base_url:', base)
    
    async with async_playwright() as p:
        browser = await p.chromium.launch(headless=True)
        context = await browser.new_context()
        page = await context.new_page()
        await page.goto('file://' + html_path, wait_until='networkidle', timeout=90000)
        pdf_path = os.path.join(base, 'report_final.pdf')
        await page.pdf(path=pdf_path, format='A4', print_background=True, margin={'top':'1cm','bottom':'1cm','left':'1cm','right':'1cm'})
        await browser.close()
    
    print('PDF written to', pdf_path)
    print('size_kb:', round(os.path.getsize(pdf_path)/1024, 1))
    r = PdfReader(pdf_path)
    print('pages:', len(r.pages))
    img_count = 0
    for i, page in enumerate(r.pages):
        resources = page.get('/Resources', {})
        if '/XObject' in resources:
            xobj = resources['/XObject']
            obj = xobj.get_object()
            for key, val in obj.items():
                if val.get('/Subtype') == '/Image':
                    w = val.get('/Width', 0)
                    h = val.get('/Height', 0)
                    print(f'  Page {i+1}: image {key} {w}x{h}')
                    if w > 100 and h > 100:
                        img_count += 1
    print(f'Real embedded images (>100x100): {img_count}')

asyncio.run(main())
