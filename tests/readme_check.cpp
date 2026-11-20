/**
 * Checks that the C++ code of the README comes from the compiled examples.
 *
 * Every ```cpp block of the README must follow a line "<!-- from examples/<name>.cpp -->", and
 * its lines must appear in this file, consecutively and in the same order. The spaces at the
 * beginning and at the end of the lines and the empty lines are ignored.
 *
 *   kff_readme_check README.md <directory of the project>
 */
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

static std::string trim(const std::string & line) {
	const size_t first = line.find_first_not_of(" \t\r");
	if (first == std::string::npos)
		return "";
	const size_t last = line.find_last_not_of(" \t\r");
	return line.substr(first, last - first + 1);
}

/** Non empty lines, without their spaces at the beginning and at the end */
static std::vector<std::string> significant_lines(std::istream & is) {
	std::vector<std::string> lines;
	std::string line;
	while (std::getline(is, line)) {
		const std::string t = trim(line);
		if (not t.empty())
			lines.push_back(t);
	}
	return lines;
}

/** True if block appears in lines, consecutively */
static bool contains(const std::vector<std::string> & lines, const std::vector<std::string> & block) {
	if (block.empty())
		return true;
	for (size_t start = 0; start + block.size() <= lines.size(); start++) {
		size_t i = 0;
		while (i < block.size() and lines[start + i] == block[i])
			i++;
		if (i == block.size())
			return true;
	}
	return false;
}

int main(int argc, char * argv[]) {
	if (argc != 3) {
		std::cerr << "usage: " << argv[0] << " README.md <directory of the project>" << std::endl;
		return 2;
	}
	std::ifstream readme(argv[1]);
	if (not readme) {
		std::cerr << "cannot open " << argv[1] << std::endl;
		return 2;
	}
	const std::string directory = argv[2];
	const std::string marker_start = "<!-- from ";
	const std::string marker_end = " -->";

	int errors = 0;
	int checked = 0;
	std::string line, previous, source;
	std::vector<std::string> block;
	bool in_block = false;
	int line_number = 0, block_line = 0;
	while (std::getline(readme, line)) {
		line_number++;
		const std::string t = trim(line);
		if (not in_block) {
			if (t == "```cpp" or t == "```C++" or t == "```c++") {
				in_block = true;
				block.clear();
				block_line = line_number;
				// Source given by the last non empty line before the block
				source.clear();
				if (previous.compare(0, marker_start.size(), marker_start) == 0 and previous.size() > marker_start.size() + marker_end.size()
						and previous.compare(previous.size() - marker_end.size(), marker_end.size(), marker_end) == 0)
					source = previous.substr(marker_start.size(), previous.size() - marker_start.size() - marker_end.size());
			} else if (not t.empty()) {
				previous = t;
			}
			continue;
		}
		if (t != "```") {
			if (not t.empty())
				block.push_back(t);
			continue;
		}

		// End of a block of code
		in_block = false;
		checked++;
		if (source.empty()) {
			std::cerr << argv[1] << ":" << block_line << ": C++ block without a line <!-- from examples/<name>.cpp --> before it" << std::endl;
			errors++;
			continue;
		}
		std::ifstream file(directory + "/" + source);
		if (not file) {
			std::cerr << argv[1] << ":" << block_line << ": cannot open " << source << std::endl;
			errors++;
			continue;
		}
		if (not contains(significant_lines(file), block)) {
			std::cerr << argv[1] << ":" << block_line << ": the block is not a part of " << source << std::endl;
			errors++;
		}
	}
	if (in_block) {
		std::cerr << argv[1] << ":" << block_line << ": block not closed" << std::endl;
		errors++;
	}

	std::cout << checked << " C++ blocks checked, " << errors << " errors" << std::endl;
	return errors == 0 ? 0 : 1;
}
