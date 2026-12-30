#!/bin/sh
set -eu
# Linux, including WSL. The optional win argument also builds a small Windows
# calling-convention library with no external runtime or imported functions.
gcc -O3 -mpopcnt -mavx2 -std=c11 -shared -fPIC ranktag.c -o ranktag.so
if [ "$#" -ge 1 ] && [ "$1" = win ]; then
    gcc -O3 -mpopcnt -mavx2 -mabi=ms -fno-stack-protector -fno-asynchronous-unwind-tables -ffreestanding -nostdlib -c ranktag.c -o ranktag.elf.o
    objcopy -O pe-x86-64 -R .comment -R .note.GNU-stack ranktag.elf.o ranktag.win.o
    ld -mi386pep --dll --entry 0 --export-all-symbols -o ranktag.dll ranktag.win.o
fi
