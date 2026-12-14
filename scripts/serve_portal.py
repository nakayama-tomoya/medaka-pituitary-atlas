#!/usr/bin/env python3
"""公開前の確認用: ポータルを自分の Mac の中だけで表示する小さなウェブサーバー。
igv.js がファイルの一部だけを読む（HTTP Range）ので、それに対応させている。
外部からはアクセスできない（127.0.0.1 のみで待ち受け）。

usage: python3 serve_portal.py <site フォルダ> [ポート番号=8000]
"""
import os, re, sys, webbrowser, threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from functools import partial

ROOT = os.path.abspath(sys.argv[1])
PORT = int(sys.argv[2]) if len(sys.argv) > 2 else 8000


class RangeHandler(SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def end_headers(self):
        self.send_header("Accept-Ranges", "bytes")
        super().end_headers()

    def send_head(self):
        rng = self.headers.get("Range")
        path = self.translate_path(self.path)
        if not rng or os.path.isdir(path) or not os.path.isfile(path):
            return super().send_head()
        m = re.match(r"bytes=(\d*)-(\d*)$", rng.strip())
        size = os.path.getsize(path)
        if not m:
            return super().send_head()
        a, b = m.groups()
        if a == "":
            start, end = max(0, size - int(b)), size - 1
        else:
            start, end = int(a), (int(b) if b else size - 1)
        end = min(end, size - 1)
        if start > end:
            self.send_error(416)
            return None
        f = open(path, "rb")
        f.seek(start)
        self.send_response(206)
        self.send_header("Content-Type", self.guess_type(path))
        self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        self.send_header("Content-Length", str(end - start + 1))
        self.end_headers()
        self._remaining = end - start + 1
        return f

    def copyfile(self, source, outputfile):
        n = getattr(self, "_remaining", None)
        if n is None:
            return super().copyfile(source, outputfile)
        while n > 0:
            buf = source.read(min(1 << 16, n))
            if not buf:
                break
            outputfile.write(buf)
            n -= len(buf)
        self._remaining = None


handler = partial(RangeHandler, directory=ROOT)
for port in range(PORT, PORT + 20):
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", port), handler)
        break
    except OSError:
        continue
url = f"http://localhost:{port}/"
print(f"表示中: {url}  （このウィンドウで Ctrl+C を押すと終了します）")
threading.Timer(1.0, lambda: webbrowser.open(url)).start()
try:
    httpd.serve_forever()
except KeyboardInterrupt:
    print("終了しました")
