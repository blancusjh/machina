#!/usr/bin/env python3
import sys
from pathlib import Path

source, destination, symbol = sys.argv[1:]
data = Path(source).read_bytes()
target = Path(destination)
target.parent.mkdir(parents=True, exist_ok=True)
rows = [", ".join(str(b) for b in data[i:i+24]) for i in range(0, len(data), 24)]
target.write_text("#pragma once\ninline constexpr unsigned char " + symbol + "_DATA[] = {\n" +
                  ",\n".join(rows) + "\n};\ninline constexpr unsigned int " + symbol +
                  "_SIZE = " + str(len(data)) + ";\n")
