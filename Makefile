CC ?= gcc
CFLAGS ?= -g -O2
CFLAGS += -Wall -fPIC -DPIC $(shell pkg-config --cflags alsa fftw3f)
LDLIBS = $(shell pkg-config --libs alsa fftw3f) -lm
PLUGIN_DIR ?= $(shell pkg-config --variable=libdir alsa)/alsa-lib

TARGET = libasound_module_pcm_freesurround.so
OBJS = pcm_freesurround.o channelmaps.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) -shared $(LDFLAGS) -Wl,-soname,$(TARGET) -o $@ $(OBJS) $(LDLIBS)

$(OBJS): channelmaps.h

install: $(TARGET)
	install -D -m 755 $(TARGET) $(DESTDIR)$(PLUGIN_DIR)/$(TARGET)

uninstall:
	rm -f $(DESTDIR)$(PLUGIN_DIR)/$(TARGET)

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all install uninstall clean
