CC = gcc -O0 -g

OBJ = ./main.o \
      ./utils.o \
      ./hash_func.o \
      ./str.o \
      ./hash.o

proj: $(OBJ)
	$(CC) -o proj $(OBJ) -lz -lm -lpthread

.PHONY: clean
clean:
	rm -f *.o proj
