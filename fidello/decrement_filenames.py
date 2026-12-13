
from pathlib import Path
import re
import uuid

directory = Path(".")
index = directory / "index.md"

# Find files matching _02[a-z]*.md
files = sorted(directory.glob("_02[d-z]*.md"))

# Construct old filename -> new filename mappings
renames = {}

for file in files:
    match = re.fullmatch(r"_02([a-z])(.*)\.md", file.name)

    if not match:
        continue

    letter, remainder = match.groups()

    if letter == "a":
        raise ValueError(f"Cannot decrement 'a': {file.name}")

    new_name = f"_02{chr(ord(letter) - 1)}{remainder}.md"
    renames[file.name] = new_name

# Check that index.md exists
if not index.is_file():
    raise FileNotFoundError("index.md was not found.")

# Check for filename collisions
sources = set(renames)
targets = set(renames.values())

for target in targets:
    if (directory / target).exists() and target not in sources:
        raise FileExistsError(f"Destination already exists: {target}")

# Display proposed changes
for old, new in renames.items():
    print(f"{old} -> {new}")

# Read index.md and replace references
content = index.read_text(encoding="utf-8")

for old, new in renames.items():
    content = content.replace(old, new)

# Rename via temporary filenames to avoid collisions
temporary = {}

for old in renames:
    temp = f".rename-{uuid.uuid4().hex}.tmp"
    (directory / old).rename(directory / temp)
    temporary[temp] = renames[old]

for temp, new in temporary.items():
    (directory / temp).rename(directory / new)

# Update index.md
index.write_text(content, encoding="utf-8")

print("\nRenaming and index.md updates completed.")

