#!/bin/sh
set -eu
gcc -O3 -march=native -std=c11 -shared -fPIC rapidr.c -o rapidr.so
if [ "${1:-}" = win ]; then
  gcc -O3 -march=native -mabi=ms -fno-stack-protector -fno-asynchronous-unwind-tables -ffreestanding -nostdlib -c rapidr.c -o rapidr.elf.o
  ld -T rapid.lds -o rapidr.img rapidr.elf.o
  objcopy -O pe-x86-64 -R .comment -R .note.GNU-stack rapidr.img rapidr.win.o
  ld -mi386pep --dll --entry 0 --export-all-symbols -o rapidr.dll rapidr.win.o
fi
