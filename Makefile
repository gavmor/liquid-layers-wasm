.PHONY: build dist test sanitizer serve clean

BUILD_DIR := build/Release
SANITIZER_BIN := build/pvfs_sanitizer

build:
	emcmake cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=Release
	cmake --build $(BUILD_DIR) -j

dist: build
	@mkdir -p dist
	cp $(BUILD_DIR)/pvfs2d_single.js dist/pvfs2d.js
	cp $(BUILD_DIR)/pvfs2d_browser.js dist/pvfs2d.browser.js
	cp $(BUILD_DIR)/pvfs2d_single.d.ts dist/pvfs2d.d.ts

test: build
	node test/smoke.test.mjs

sanitizer:
	@mkdir -p build
	clang++ -std=c++23 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
		-Isrc src/pvfs.cpp src/pvfs_chemistry.cpp src/pvfs_collision.cpp src/pvfs_interaction.cpp \
		src/pvfs_query.cpp src/pvfs_ops.cpp src/pvfs_springs.cpp test/sanitizer.cpp \
		-o $(SANITIZER_BIN)
	./$(SANITIZER_BIN)

serve: build
	@echo "Serving demo at http://localhost:8080"
	python3 -m http.server 8080 --directory $(BUILD_DIR)

clean:
	rm -rf build
