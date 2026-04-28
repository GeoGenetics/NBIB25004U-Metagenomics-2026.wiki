## Navigating in Unix/HPC
```
pwd                         # Display the current working directory
ls                          # List the contents of the current directory
ls -a | --all               # List all contents, including hidden files
ls -l                       # List detailed listing (permissions, size, date)
ls -lh | --human-readable   # Show detailed listing with readable file sizes
ls -t                       # Sort contents by last modified time (newest first)
ls -lrt                     # Sort by modification time (oldest first, detailed view)
tree                        # Display directory structure as a tree
tree -d                     # Display directory structure (directories only)
cd foo                      # Change into the 'foo' subdirectory
cd                          # Navigate to the home directory
cd ~                        # Navigate to the home directory
cd -                        # Return to the previous directory
```

## Creating and Deleting Directories
```
mkdir foo                       # Create a directory named 'foo'
mkdir -p foo                    # Create 'foo' if it does not exist; no error if it already exists
mkdir foo bar                   # Create multiple directories ('foo' and 'bar')
mkdir -p foo/bar                # Create nested directories; parent directories are created if needed
rmdir foo                       # Delete empty directory
rm -r|--recursive foo           # Delete directory including contents
```
## Writing Files
```
touch foo.txt                    #  Create an empty file
echo "Hello World" > foo.txt     # Write text to a file (overwrite)
echo "Another line" >> foo.txt   # Append text to a file
nano foo.txt                     # Open file in nano editor, * Save: Ctrl + O Enter * Exit: Ctrl + X
vim foo.txt                      # Open file in vim editor, * Press i to enter insert mode, * Press Esc, then type :wq to save and exit, * Type :q! to quit without saving
```

## Reading Files
```
cat foo.txt            # Print all contents
less foo.txt           # Print some contents at a time
head foo.txt           # Print top 10 lines of file
tail foo.txt           # Print bottom 10 lines of file
open foo.txt           # Open file in the default editor
wc foo.txt             # List number of lines words and characters in the file
```
# File Permissions (Unix / HPC)

## Permission Values

| Value | Permission              | Symbol | Binary |
|------|------------------------|--------|--------|
| 7    | Read, write, execute   | rwx    | 111    |
| 6    | Read, write            | rw-    | 110    |
| 5    | Read, execute          | r-x    | 101    |
| 4    | Read only              | r--    | 100    |
| 3    | Write, execute         | -wx    | 011    |
| 2    | Write only             | -w-    | 010    |
| 1    | Execute only           | --x    | 001    |
| 0    | No permissions         | ---    | 000    |

> **Note:** For directories, **execute (`x`) means you can enter the directory**.


## Permission Structure

Permissions are assigned to three groups:

- **u (user)** – file owner  
- **g (group)** – group members  
- **o (others)** – everyone else  
- **a (all)** – user, group, and others  


## Modifying Permissions (chmod)
```
ls -l /foo.sh             # List file permissions
chmod 755 foo.sh          # Set permissions to rwxr-xr-x, make it executable safely
chmod 644 foo.sh          # Set permissions to rw-r--r--, safe readable script
chmod u+x foo.sh          # Give the user execute permission
chmod g+x foo.sh          # Give the group execute permission
chmod g+rwx foo.sh        # Give read, write, and execute permissions to group
chmod u-x,g-x foo.sh      # Take away the user and group execute permission
chmod u+x,g+x,o+x foo.sh  # Give everybody execute permission
chmod a+x foo.sh          # Give everybody execute permission
chmod +x foo.sh           # Give everybody execute permission
chmod a+rwx foo.sh        # Give read, write, and execute permissions to everyone, it means * Anyone can **Modify** the file and **Delete** or **Overwrite** it
```

## Bash scripting cheat sheet
This content is adapted from: https://github.com/RehanSaeed/Bash-Cheat-Sheet?tab=readme-ov-file
Another useful link: https://devhints.io/bash