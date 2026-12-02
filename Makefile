CC = gcc -O2 -g

OBJ = ./main.o \
      ./utils.o \
      ./hash_func.o \
      ./str.o \
      ./hash.o

gem2mtx: $(OBJ)
	$(CC) -o gem2mtx $(OBJ) -lz -lm -lpthread

.PHONY: clean
clean:
	rm -f *.o gem2mtx
