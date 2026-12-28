CXX      = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -pthread

CXXVALGRIND = valgrind --leak-check=full --show-leak-kinds=all --track-origins=yes 
TARGET = a.out
SRCS   = main.cpp utils.cpp init.cpp utils_second.cpp
OBJS   = $(SRCS:.cpp=.o)
ARGS   =

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c -o $@ $<

run: $(TARGET)
	./$(TARGET) $(ARGS)

vg: $(TARGET)
	$(CXXVALGRIND) ./$(TARGET) $(ARGS)

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all run clean
