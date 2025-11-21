# cordic

Quite inefficient, simple CORDIC algorithm implementation in C for educational purposes.

## Components

This repo contains a library and a CLI application.

### Library

The C library can be included in C source code with:

```c
#include "cordic.h"
```

Then during compilation, remember compiling the cordic source file along with your code:
```sh
gcc -o my-program my-source.c cordic.c
```

### CLI App

The CLI application can be compiled with:

```sh
gcc -o cordic cordic-cli.c cordic.c
```

After compilation, you can check the usage options with the following command:
```sh
./cordic --help
```