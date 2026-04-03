# HW2 Readme

This document describes how to compile, run, and clean the project using the provided Makefile.

**Important:** All `make` commands should be executed from this `src/` directory.

---

## How to Compile

To compile the source code, use the `make` command. This will create an executable file named `hw3` inside the `../bin/` directory.

```bash
make
```

---

## How to Run

To execute the program, use the `make run` command and pass the required command-line arguments through the `ARGS` variable.

The program requires three arguments: `<input LEF> <input DEF> <output DEF>`.

**Note:** The paths for the input and output files must be relative to the `src/` directory.

### Example

Here is an example of how to run the program with the `public1` test case:

```bash
make run ARGS="../testcase/public1.lef ../testcase/public1.def ../output/public1.def"
```

---

## How to Clean

To remove all compiled files and the `bin/` directory, use the `make clean` command.

```bash
make clean
```
